"""The C API of plegma (`capi/plegma.h`), built as `build/libplegma.so` (`pixi run build-capi`): the consensus of a read set
(`plegma.consensus`) for a C or C++ caller that assembles many, a homopolymer model loaded once and shared.

Handles are heap boxes the caller frees (`plegma_model_free`, `plegma_result_free`); nothing raises across the
boundary: a failure, or a wrong argument, comes back as a result holding its message (`plegma_result_error`), or a
null model with the message written into the caller's buffer. A model is read-only once made, so threads may share
one; every call is re-entrant.
"""

from std.sys import size_of
from std.atomic import Atomic
from std.memory import Layout, alloc

from karan import Costs
from karan.common import spread, thread_count

from plegma.clustered import Clustered, clustered_consensus
from plegma.consensus import ConsensusOptions, ConsensusScratch, consensus
from plegma.gfa import write_gfa
from plegma.graph import Graph
from plegma.homopolymer import STRAND_UNKNOWN, HomopolymerModel
from plegma.kernel import BOTH
from plegma.phased import phased_consensus
from plegma.poa import Poa, poa, poa_with_scratch
from plegma.reference import (
    FRAG_INTERNAL,
    FRAG_LEFT,
    FRAG_RIGHT,
    PGREALIGN_AMBIG_COST,
    REFERENCE_MEMORY,
    ambig_cost_from_scores,
    asm5_costs,
    costs_from_scores,
    on_reference,
    on_reference_with_fragments,
    pgrealign_costs,
)
from plegma.build_id import BUILD_ID
from plegma.version import VERSION

comptime Bytes = Pointer[UInt8, MutUntrackedOrigin]
comptime Model = Pointer[HomopolymerModel, MutUntrackedOrigin]
comptime Scratch = Pointer[ConsensusScratch, MutUntrackedOrigin]

comptime _VERSION = VERSION + "\x00"
"""`plegma_version`'s text, NUL-ended; the header's PLEGMA_VERSION_* agree (test_capi checks)."""

comptime _BUILD_ID = BUILD_ID + "\x00"
"""`plegma_build_id`'s text, NUL-ended (release tag + commit SHA for static builds)."""


struct Result(Movable):
    """A consensus call's outcome: its sequences (`parts`), or the message of what failed (`error`, NUL-ended); of a
    clustered call also each part's reads (`members`) and each read's alignment (`cigars`, NUL-ended, and
    `placements`: cluster, cost and the four span ends, as plegma_placement holds them).
    """

    var parts: List[List[UInt8]]
    var error: List[UInt8]
    var members: List[List[Int32]]
    var cigars: List[List[UInt8]]
    var placements: List[Int64]
    var joined: List[UInt8]
    var margins: List[Int64]
    var reversed: List[UInt8]

    def __init__(out self):
        self.parts = List[List[UInt8]]()
        self.error = List[UInt8]()
        self.members = List[List[Int32]]()
        self.cigars = List[List[UInt8]]()
        self.placements = List[Int64]()
        self.joined = List[UInt8]()
        self.margins = List[Int64]()
        self.reversed = List[UInt8]()


def _box[T: Movable](var value: T) -> Pointer[T, MutUntrackedOrigin]:
    var allocation = alloc(Layout[T](length=1))
    allocation.unsafe_ptr().unsafe_write(value^)
    return allocation^.unsafe_leak()


def _unbox[T: Movable & Deinitable](pointer: Optional[Pointer[T, MutUntrackedOrigin]]):
    if case .some(p) = pointer:
        _ = p.unsafe_take_pointee()
        p.unsafe_free()


def _text(pointer: Bytes, length: Int) -> String:
    return String(unsafe_from_utf8=Span(unsafe_ptr=pointer, length=length))


def _c_string_length(pointer: Bytes) -> Int:
    var n = 0
    while pointer[unsafe_offset=n] != 0:
        n += 1
    return n


def _write_error(
    message: String,
    error: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    error_size: Int,
):
    """`message` into the caller's buffer, cut to fit, NUL-ended (nothing without a buffer)."""
    if not error or error_size <= 0:
        return
    var out = error.value()
    var bytes = message.as_bytes()
    var n = min(len(bytes), error_size - 1)
    for i in range(n):
        out[unsafe_offset=i] = bytes[i]
    out[unsafe_offset=n] = 0


@fieldwise_init
struct _Field(TrivialRegisterPassable):
    """A plegma_options field: its byte offset (each field 4 bytes)."""

    var offset: Int


comptime _SIZE = _Field(0)
comptime _POLISH_ROUNDS = _Field(4)
comptime _LIKELY_ROUNDS = _Field(8)
comptime _PINNED = _Field(12)
comptime _MIN_COVER = _Field(16)
comptime _MATCH = _Field(20)
comptime _MISMATCH = _Field(24)
comptime _GAP_OPEN1 = _Field(28)
comptime _GAP_EXTEND1 = _Field(32)
comptime _GAP_OPEN2 = _Field(36)
comptime _GAP_EXTEND2 = _Field(40)
comptime _BAND_B = _Field(44)
comptime _BAND_F = _Field(48)
comptime _BAND_MAX = _Field(52)
comptime _NOISE_RUN = _Field(56)
comptime _TWO_LENGTHS_DB = _Field(60)
comptime _THREADS = _Field(64)
comptime _BATCH_SIZE = _Field(68)
comptime _STRAND = _Field(72)
comptime _ORDER = _Field(76)
comptime _MODE = _Field(80)
comptime _OPTIONS_SIZE = 84
"""sizeof(plegma_options) in this library's plegma.h."""
comptime _LEGACY_OPTIONS_SIZE = 64
"""sizeof(plegma_options) in the plegma.h of 0.3 and before: all a caller of the bare plegma_options_init has."""


struct _Options:
    """A caller's plegma_options: the fields its `size` covers; a field past it (a caller built against an older
    plegma.h) is left at its default."""

    var at: Bytes
    var size: Int

    def __init__(out self, at: Bytes):
        self.at = at
        self.size = Int(at.unsafe_bitcast[UInt32]()[])

    def has(self, field: _Field) -> Bool:
        return field.offset + 4 <= self.size

    def int(self, field: _Field, default: Int) -> Int:
        if not self.has(field):
            return default
        return Int(self.at.unsafe_offset(field.offset).unsafe_bitcast[Int32]()[])

    def float(self, field: _Field, default: Float64) -> Float64:
        if not self.has(field):
            return default
        return _decimal(self.at.unsafe_offset(field.offset).unsafe_bitcast[Float32]()[])


def _set_int(at: Bytes, field: _Field, value: Int):
    at.unsafe_offset(field.offset).unsafe_bitcast[Int32]()[] = Int32(value)


def _settings(at: Bytes) raises -> ConsensusOptions:
    """The caller's plegma_options as `ConsensusOptions`, each value checked."""
    var given = _Options(at)
    if given.size < 4 or given.size > 4096:
        raise Error(t"plegma_options.size is {given.size}: set the options with plegma_options_init first")
    var options = ConsensusOptions()
    options.polish_rounds = given.int(_POLISH_ROUNDS, options.polish_rounds)
    options.likely_rounds = given.int(_LIKELY_ROUNDS, options.likely_rounds)
    options.poa.seeded = given.int(_PINNED, 1 if options.poa.seeded else 0) != 0
    options.poa.min_cover = given.int(_MIN_COVER, options.poa.min_cover)
    ref scoring = options.poa.scoring
    scoring.match_score = Int32(given.int(_MATCH, Int(scoring.match_score)))
    scoring.mismatch = Int32(given.int(_MISMATCH, Int(scoring.mismatch)))
    scoring.open1 = Int32(given.int(_GAP_OPEN1, Int(scoring.open1)))
    scoring.extend1 = Int32(given.int(_GAP_EXTEND1, Int(scoring.extend1)))
    scoring.open2 = Int32(given.int(_GAP_OPEN2, Int(scoring.open2)))
    scoring.extend2 = Int32(given.int(_GAP_EXTEND2, Int(scoring.extend2)))
    options.poa.band_b = given.int(_BAND_B, options.poa.band_b)
    options.poa.band_f = given.float(_BAND_F, options.poa.band_f)
    options.poa.band_max = given.int(_BAND_MAX, options.poa.band_max)
    options.noise_run = given.int(_NOISE_RUN, options.noise_run)
    options.two_lengths_db = given.float(_TWO_LENGTHS_DB, options.two_lengths_db)
    options.poa.threads = given.int(_THREADS, options.poa.threads)
    options.poa.batch_size = given.int(_BATCH_SIZE, options.poa.batch_size)
    options.poa.strand = given.int(_STRAND, 1 if options.poa.strand else 0) != 0
    options.poa.order = given.int(_ORDER, options.poa.order)
    options.poa.mode = given.int(_MODE, options.poa.mode)
    options.check()
    return options^


def _decimal(value: Float32) -> Float64:
    """The decimal a caller wrote, from the float it reached the library as: the one with the fewest decimal places
    (up to 9) that rounds to `value`, so 0.01 is 0.01 as `plegma poa -f 0.01` reads it, not 0.0099999998 (whose band
    at 100 letters is a letter narrower)."""
    var wide = Float64(value)
    var scale = 1.0
    for _ in range(10):
        var near = (wide * scale).__round__() / scale
        if Float32(near) == value:
            return near
        scale *= 10.0
    return wide


@export
def plegma_version() abi("C") -> Pointer[UInt8, ImmStaticOrigin]:
    return _VERSION.ptr()


@export
def plegma_build_id() abi("C") -> Pointer[UInt8, ImmStaticOrigin]:
    return _BUILD_ID.ptr()


@export
def plegma_options_init(settings: Settings) abi("C"):
    """`settings` filled with the defaults of its first 64 bytes (nothing for a null pointer). Only a binary built
    against plegma.h before `batch_size` and `threads` calls this symbol (the header now maps the name onto
    `plegma_options_init_sized` with the caller's size), and its struct has those 64 bytes.
    """
    if not settings:
        return
    _options_init_sized(settings.value(), _LEGACY_OPTIONS_SIZE)


@export
def plegma_options_init_sized(settings: Settings, struct_size: Int) abi("C"):
    """`settings` filled with the defaults for all fields fitting within `struct_size` bytes."""
    if not settings or struct_size < 4:
        return
    _options_init_sized(settings.value(), struct_size)


def _options_init_sized(settings: Bytes, struct_size: Int):
    var defaults = ConsensusOptions()
    var written = min(struct_size, _OPTIONS_SIZE)
    settings.unsafe_bitcast[UInt32]()[] = UInt32(written)
    if _POLISH_ROUNDS.offset + 4 <= written:
        _set_int(settings, _POLISH_ROUNDS, defaults.polish_rounds)
    if _LIKELY_ROUNDS.offset + 4 <= written:
        _set_int(settings, _LIKELY_ROUNDS, defaults.likely_rounds)
    if _PINNED.offset + 4 <= written:
        _set_int(settings, _PINNED, 1 if defaults.poa.seeded else 0)
    if _MIN_COVER.offset + 4 <= written:
        _set_int(settings, _MIN_COVER, defaults.poa.min_cover)
    ref scoring = defaults.poa.scoring
    if _MATCH.offset + 4 <= written:
        _set_int(settings, _MATCH, Int(scoring.match_score))
    if _MISMATCH.offset + 4 <= written:
        _set_int(settings, _MISMATCH, Int(scoring.mismatch))
    if _GAP_OPEN1.offset + 4 <= written:
        _set_int(settings, _GAP_OPEN1, Int(scoring.open1))
    if _GAP_EXTEND1.offset + 4 <= written:
        _set_int(settings, _GAP_EXTEND1, Int(scoring.extend1))
    if _GAP_OPEN2.offset + 4 <= written:
        _set_int(settings, _GAP_OPEN2, Int(scoring.open2))
    if _GAP_EXTEND2.offset + 4 <= written:
        _set_int(settings, _GAP_EXTEND2, Int(scoring.extend2))
    if _BAND_B.offset + 4 <= written:
        _set_int(settings, _BAND_B, defaults.poa.band_b)
    if _BAND_F.offset + 4 <= written:
        settings.unsafe_offset(_BAND_F.offset).unsafe_bitcast[Float32]()[] = Float32(defaults.poa.band_f)
    if _BAND_MAX.offset + 4 <= written:
        _set_int(settings, _BAND_MAX, defaults.poa.band_max)
    if _NOISE_RUN.offset + 4 <= written:
        _set_int(settings, _NOISE_RUN, defaults.noise_run)
    if _TWO_LENGTHS_DB.offset + 4 <= written:
        settings.unsafe_offset(_TWO_LENGTHS_DB.offset).unsafe_bitcast[Float32]()[] = Float32(defaults.two_lengths_db)
    if _THREADS.offset + 4 <= written:
        _set_int(settings, _THREADS, defaults.poa.threads)
    if _BATCH_SIZE.offset + 4 <= written:
        _set_int(settings, _BATCH_SIZE, defaults.poa.batch_size)
    if _STRAND.offset + 4 <= written:
        _set_int(settings, _STRAND, 1 if defaults.poa.strand else 0)
    if _ORDER.offset + 4 <= written:
        _set_int(settings, _ORDER, defaults.poa.order)
    if _MODE.offset + 4 <= written:
        _set_int(settings, _MODE, defaults.poa.mode)


@export
def plegma_model_load(
    path: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    error: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    error_size: Int,
) abi("C") -> Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]]:
    if not path:
        _write_error("plegma_model_load: no path", error, error_size)
        return None
    try:
        return _box(HomopolymerModel.load(_text(path.value(), _c_string_length(path.value()))))
    except e:
        _write_error(String(e), error, error_size)
        return None


@export
def plegma_model_parse(
    text: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    length: Int,
    error: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    error_size: Int,
) abi("C") -> Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]]:
    if length < 0 or length >= _TOO_MANY:
        _write_error("plegma_model_parse: length out of range", error, error_size)
        return None
    if not text and length > 0:
        _write_error("plegma_model_parse: no text", error, error_size)
        return None
    try:
        return _box(HomopolymerModel.parse(_text(text.value(), length) if text and length > 0 else String()))
    except e:
        _write_error(String(e), error, error_size)
        return None


@export
def plegma_model_free(model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]]) abi("C"):
    _unbox(model)


@export
def plegma_scratch_create() abi("C") -> Scratch:
    return _box(ConsensusScratch())


@export
def plegma_scratch_free(scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]]) abi("C"):
    _unbox(scratch)


def _letter(c: UInt8) -> UInt8:
    """A read's byte as the consensus takes it: A, C, G, T (either case) as upper case, anything else N."""
    var upper = c & 0xDF
    if upper == 0x41 or upper == 0x43 or upper == 0x47 or upper == 0x54:
        return upper
    return 0x4E


comptime Sequences = Optional[Pointer[Optional[Pointer[UInt8, MutUntrackedOrigin]], MutUntrackedOrigin]]
comptime Lengths = Optional[Pointer[Int, MutUntrackedOrigin]]
comptime Values = Optional[Pointer[Int32, MutUntrackedOrigin]]
comptime Settings = Optional[Pointer[UInt8, MutUntrackedOrigin]]


comptime _TOO_MANY = 1 << 40
"""No read set or read is this long: a count or length past it is a caller's mistake (a negative size_t, an
uninitialised one), refused before anything is allocated for it."""


def _load_reads[
    upper: Bool
](count: Int, sequences: Sequences, lengths: Lengths, mut seqs: List[List[UInt8]],) raises:
    if count < 0 or count >= _TOO_MANY:
        raise Error(t"count {count}: must be 0 or more, and fewer than {_TOO_MANY}")
    if count > 0 and (not sequences or not lengths):
        raise Error("sequences and lengths must be given for count > 0")
    for r in range(count):
        var n = lengths.value()[unsafe_offset=r]
        var source = sequences.value()[unsafe_offset=r]
        if n < 0 or n >= _TOO_MANY:
            raise Error(t"read {r}: length {n}: must be 0 or more, and fewer than {_TOO_MANY}")
        if n > 0 and not source:
            raise Error(t"read {r}: no letters for length {n}")
        var seq = List[UInt8](capacity=n)
        if n > 0:
            var src = source.value()
            for i in range(n):
                comptime if upper:
                    seq.append(_upper_letter(src[unsafe_offset=i]))
                else:
                    seq.append(_letter(src[unsafe_offset=i]))
        seqs.append(seq^)


def _reads(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    mut seqs: List[List[UInt8]],
    mut anchor_of: List[Int],
    mut strand_of: List[Int],
) raises:
    """The caller's reads, anchors and strands (unset ones at their defaults); `consensus` checks the values."""
    _load_reads[False](count, sequences, lengths, seqs)
    for r in range(count):
        anchor_of.append(Int(anchors.value()[unsafe_offset=r]) if anchors else BOTH)
        strand_of.append(Int(strands.value()[unsafe_offset=r]) if strands else STRAND_UNKNOWN)


def _consensus(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
) raises -> List[List[UInt8]]:
    # Not reserved for `count`: `_reads` checks it first (a size_t of -1 would abort the allocation).
    var seqs = List[List[UInt8]]()
    var anchor_of = List[Int]()
    var strand_of = List[Int]()
    _reads(count, sequences, lengths, anchors, strands, seqs, anchor_of, strand_of)
    var options = _settings(settings.value()) if settings else ConsensusOptions()
    if scratch:
        if model:
            return consensus(
                scratch.value()[],
                seqs^,
                anchor_of,
                strand_of,
                options,
                model.value()[],
            )
        return consensus(scratch.value()[], seqs^, anchor_of, strand_of, options)
    if model:
        return consensus(seqs^, anchor_of, strand_of, options, model.value()[])
    return consensus(seqs^, anchor_of, strand_of, options)


def _clustered(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    max_clusters: Int,
    min_freq: Float64,
    mut result: Result,
) raises:
    # Not reserved for `count`: `_reads` checks it first (a size_t of -1 would abort the allocation).
    var seqs = List[List[UInt8]]()
    var anchor_of = List[Int]()
    var strand_of = List[Int]()
    _reads(count, sequences, lengths, anchors, strands, seqs, anchor_of, strand_of)
    var options = _settings(settings.value()) if settings else ConsensusOptions()
    var got: Clustered
    if scratch:
        if model:
            got = clustered_consensus(
                scratch.value()[],
                seqs^,
                anchor_of,
                strand_of,
                max_clusters,
                min_freq,
                options,
                model.value()[],
            )
        else:
            got = clustered_consensus(
                scratch.value()[],
                seqs^,
                anchor_of,
                strand_of,
                max_clusters,
                min_freq,
                options,
            )
    elif model:
        got = clustered_consensus(
            seqs^,
            anchor_of,
            strand_of,
            max_clusters,
            min_freq,
            options,
            model.value()[],
        )
    else:
        got = clustered_consensus(seqs^, anchor_of, strand_of, max_clusters, min_freq, options)
    _held(got^, result)


@export
def plegma_consensus_with_scratch(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    try:
        result.parts = _consensus(
            scratch,
            count,
            sequences,
            lengths,
            anchors,
            strands,
            model,
            settings,
        )
    except e:
        result.parts.clear()
        result.error = List[UInt8](String(e).as_bytes())
        result.error.append(0)
    return _box(result^)


@export
def plegma_consensus(
    count: Int,
    sequences: Optional[Pointer[Optional[Pointer[UInt8, MutUntrackedOrigin]], MutUntrackedOrigin]],
    lengths: Optional[Pointer[Int, MutUntrackedOrigin]],
    anchors: Optional[Pointer[Int32, MutUntrackedOrigin]],
    strands: Optional[Pointer[Int32, MutUntrackedOrigin]],
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Optional[Pointer[UInt8, MutUntrackedOrigin]],
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    return plegma_consensus_with_scratch(None, count, sequences, lengths, anchors, strands, model, settings)


@export
def plegma_clustered_consensus_with_scratch(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    max_clusters: Int32,
    min_freq: Float32,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    try:
        _clustered(
            scratch,
            count,
            sequences,
            lengths,
            anchors,
            strands,
            model,
            settings,
            Int(max_clusters),
            _decimal(min_freq),
            result,
        )
    except e:
        result = Result()
        result.error = List[UInt8](String(e).as_bytes())
        result.error.append(0)
    return _box(result^)


@export
def plegma_clustered_consensus(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    max_clusters: Int32,
    min_freq: Float32,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    return plegma_clustered_consensus_with_scratch(
        None,
        count,
        sequences,
        lengths,
        anchors,
        strands,
        model,
        settings,
        max_clusters,
        min_freq,
    )


def _phased(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    haplotypes: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    mut result: Result,
) raises:
    # Not reserved for `count`: `_reads` checks it first (a size_t of -1 would abort the allocation).
    var seqs = List[List[UInt8]]()
    var anchor_of = List[Int]()
    var strand_of = List[Int]()
    _reads(count, sequences, lengths, anchors, strands, seqs, anchor_of, strand_of)
    if count > 0 and not haplotypes:
        raise Error("haplotypes must be given for count > 0")
    var haps = List[Int]()
    for r in range(count):
        haps.append(Int(haplotypes.value()[unsafe_offset=r]))
    var options = _settings(settings.value()) if settings else ConsensusOptions()
    var got: Clustered
    if scratch:
        if model:
            got = phased_consensus(
                scratch.value()[],
                seqs^,
                haps,
                anchor_of,
                strand_of,
                options,
                model.value()[],
            )
        else:
            got = phased_consensus(scratch.value()[], seqs^, haps, anchor_of, strand_of, options)
    elif model:
        got = phased_consensus(seqs^, haps, anchor_of, strand_of, options, model.value()[])
    else:
        got = phased_consensus(seqs^, haps, anchor_of, strand_of, options)
    _held(got^, result)


def _held(var got: Clustered, mut result: Result):
    """A clustered or phased call's outcome moved into `result`."""
    swap(result.parts, got.consensus)
    for j in got.joined:
        result.joined.append(UInt8(1) if j else UInt8(0))
    for m in got.members:
        var reads = List[Int32](capacity=len(m))
        for r in m:
            reads.append(Int32(r))
        result.members.append(reads^)
    for p in got.placements:
        var cigar = List[UInt8](p.cigar.as_bytes())
        cigar.append(0)
        result.cigars.append(cigar^)
        result.placements.append(Int64(p.cluster))
        result.placements.append(Int64(p.cost))
        result.placements.append(Int64(p.consensus_start))
        result.placements.append(Int64(p.consensus_end))
        result.placements.append(Int64(p.read_start))
        result.placements.append(Int64(p.read_end))
        result.margins.append(Int64(p.margin))
        result.reversed.append(UInt8(1) if p.reversed else UInt8(0))


@export
def plegma_phased_consensus_with_scratch(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    haplotypes: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    try:
        _phased(
            scratch,
            count,
            sequences,
            lengths,
            anchors,
            strands,
            haplotypes,
            model,
            settings,
            result,
        )
    except e:
        result = Result()
        result.error = List[UInt8](String(e).as_bytes())
        result.error.append(0)
    return _box(result^)


@export
def plegma_phased_consensus(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    strands: Values,
    haplotypes: Values,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    return plegma_phased_consensus_with_scratch(
        None,
        count,
        sequences,
        lengths,
        anchors,
        strands,
        haplotypes,
        model,
        settings,
    )


@fieldwise_init
struct _Locus(Copyable, Movable):
    """Exact ABI layout of `struct plegma_locus` in `capi/plegma.h` (6 pointers/size_t fields)."""

    var count: Int
    var sequences: Sequences
    var lengths: Lengths
    var anchors: Values
    var strands: Values
    var haplotypes: Values


comptime Loci = Optional[Pointer[_Locus, MutUntrackedOrigin]]
comptime ResultOut = Optional[Pointer[Pointer[Result, MutUntrackedOrigin], MutUntrackedOrigin]]


def _error_box(message: String) -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    result.error = List[UInt8](message.as_bytes())
    result.error.append(0)
    return _box(result^)


def _locus_bases(locus: _Locus) -> Int:
    if locus.count <= 0 or locus.count >= _TOO_MANY or not locus.lengths:
        return 0
    var total = 0
    for r in range(locus.count):
        var n = locus.lengths.value()[unsafe_offset=r]
        if n > 0 and n < _TOO_MANY:
            total += n
    return total


def _batch_order(batch_size: Int, loci_p: Pointer[_Locus, MutUntrackedOrigin]) -> List[UInt64]:
    var order = List[UInt64](capacity=batch_size)
    for i in range(batch_size):
        order.append((UInt64(_locus_bases(loci_p[unsafe_offset=i])) << 32) | UInt64(i))
    sort(order)
    order.reverse()
    return order^


def _run_batch(
    kind: Int,
    batch_size: Int,
    loci: Loci,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    max_clusters: Int,
    min_freq: Float64,
    results: ResultOut,
):
    """Shared parallel batch dispatcher for `kind` 0 (consensus), 1 (clustered), 2 (phased)."""
    if batch_size <= 0 or batch_size >= _TOO_MANY or not results:
        return
    var out_p = results.value()
    if not loci:
        for i in range(batch_size):
            out_p[unsafe_offset=i] = _error_box("loci must be given for batch_size > 0")
        return
    var options: ConsensusOptions
    try:
        options = _settings(settings.value()) if settings else ConsensusOptions()
    except e:
        var msg = String(e)
        for i in range(batch_size):
            out_p[unsafe_offset=i] = _error_box(msg)
        return
    var loci_p = loci.value()
    var workers = thread_count(options.poa.threads, batch_size)
    var sub_options = options.copy()
    sub_options.poa.threads = max(1, options.poa.threads // workers)
    var order = _batch_order(batch_size, loci_p)
    var taken = Atomic[Int64](0)

    def batch_worker(
        slot: Int,
    ) {
        mut taken,
        imm order,
        imm loci_p,
        imm kind,
        imm model,
        imm sub_options,
        imm max_clusters,
        imm min_freq,
        imm out_p,
    }:
        var scratch = ConsensusScratch()
        while True:
            var pos = Int(taken.fetch_add(1))
            if pos >= len(order):
                return
            var idx = Int(order[pos] & 0xFFFFFFFF)
            ref locus = loci_p[unsafe_offset=idx]
            var result = Result()
            try:
                var seqs = List[List[UInt8]]()
                var anchor_of = List[Int]()
                var strand_of = List[Int]()
                _reads(
                    locus.count,
                    locus.sequences,
                    locus.lengths,
                    locus.anchors,
                    locus.strands,
                    seqs,
                    anchor_of,
                    strand_of,
                )
                if kind == 0:
                    if model:
                        result.parts = consensus(
                            scratch,
                            seqs^,
                            anchor_of,
                            strand_of,
                            sub_options,
                            model.value()[],
                        )
                    else:
                        result.parts = consensus(scratch, seqs^, anchor_of, strand_of, sub_options)
                elif kind == 1:
                    var got: Clustered
                    if model:
                        got = clustered_consensus(
                            scratch,
                            seqs^,
                            anchor_of,
                            strand_of,
                            max_clusters,
                            min_freq,
                            sub_options,
                            model.value()[],
                        )
                    else:
                        got = clustered_consensus(
                            scratch,
                            seqs^,
                            anchor_of,
                            strand_of,
                            max_clusters,
                            min_freq,
                            sub_options,
                        )
                    _held(got^, result)
                else:
                    if locus.count > 0 and not locus.haplotypes:
                        raise Error("haplotypes must be given for count > 0")
                    var haps = List[Int]()
                    for r in range(locus.count):
                        haps.append(Int(locus.haplotypes.value()[unsafe_offset=r]))
                    var got: Clustered
                    if model:
                        got = phased_consensus(
                            scratch,
                            seqs^,
                            haps,
                            anchor_of,
                            strand_of,
                            sub_options,
                            model.value()[],
                        )
                    else:
                        got = phased_consensus(
                            scratch,
                            seqs^,
                            haps,
                            anchor_of,
                            strand_of,
                            sub_options,
                        )
                    _held(got^, result)
            except e:
                result = Result()
                result.error = List[UInt8](String(e).as_bytes())
                result.error.append(0)
            out_p[unsafe_offset=idx] = _box(result^)

    spread(batch_worker, workers, workers)


@export
def plegma_consensus_batch(
    batch_size: Int,
    loci: Loci,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    results: ResultOut,
) abi("C"):
    _run_batch(0, batch_size, loci, model, settings, 1, 0.25, results)


@export
def plegma_clustered_consensus_batch(
    batch_size: Int,
    loci: Loci,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    max_clusters: Int32,
    min_freq: Float32,
    results: ResultOut,
) abi("C"):
    _run_batch(
        1,
        batch_size,
        loci,
        model,
        settings,
        Int(max_clusters),
        _decimal(min_freq),
        results,
    )


@export
def plegma_phased_consensus_batch(
    batch_size: Int,
    loci: Loci,
    model: Optional[Pointer[HomopolymerModel, MutUntrackedOrigin]],
    settings: Settings,
    results: ResultOut,
) abi("C"):
    _run_batch(2, batch_size, loci, model, settings, 2, 0.25, results)


@export
def plegma_result_members(
    result: Optional[Pointer[Result, MutUntrackedOrigin]],
    part: Int,
    reads: Optional[Pointer[Optional[Pointer[Int32, MutUntrackedOrigin]], MutUntrackedOrigin]],
) abi("C") -> Int:
    if not result or part < 0 or part >= len(result.value()[].members):
        if reads:
            reads.value()[] = None
        return 0
    ref members = result.value()[].members[part]
    if reads:
        reads.value()[] = members.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]() if len(members) > 0 else None
    return len(members)


@export
def plegma_result_cigar(
    result: Optional[Pointer[Result, MutUntrackedOrigin]],
    index: Int,
    placement: Optional[Pointer[Int64, MutUntrackedOrigin]],
) abi("C") -> Optional[Pointer[UInt8, MutUntrackedOrigin]]:
    if not result or index < 0 or index >= len(result.value()[].cigars):
        return None
    ref held = result.value()[]
    if placement:
        for k in range(6):
            placement.value()[unsafe_offset=k] = held.placements[6 * index + k]
    return held.cigars[index].unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()


@export
def plegma_result_joined(result: Optional[Pointer[Result, MutUntrackedOrigin]], part: Int) abi("C") -> Int32:
    if not result or part < 0 or part >= len(result.value()[].joined):
        return 0
    return Int32(result.value()[].joined[part])


@export
def plegma_result_margin(result: Optional[Pointer[Result, MutUntrackedOrigin]], index: Int) abi("C") -> Int64:
    if not result or index < 0 or index >= len(result.value()[].margins):
        return 0
    return result.value()[].margins[index]


@export
def plegma_result_reversed(result: Optional[Pointer[Result, MutUntrackedOrigin]], index: Int) abi("C") -> Int32:
    if not result or index < 0 or index >= len(result.value()[].reversed):
        return 0
    return Int32(result.value()[].reversed[index])


@export
def plegma_result_parts(result: Optional[Pointer[Result, MutUntrackedOrigin]]) abi("C") -> Int:
    return len(result.value()[].parts) if result else 0


@export
def plegma_result_sequence(
    result: Optional[Pointer[Result, MutUntrackedOrigin]],
    part: Int,
    length: Optional[Pointer[Int, MutUntrackedOrigin]],
) abi("C") -> Optional[Pointer[UInt8, MutUntrackedOrigin]]:
    if not result or part < 0 or part >= len(result.value()[].parts):
        if length:
            length.value()[] = 0
        return None
    ref parts = result.value()[].parts
    if length:
        length.value()[] = len(parts[part])
    if len(parts[part]) == 0:
        return (
            _VERSION.ptr()
            .unsafe_offset(_VERSION.byte_length() - 1)
            .unsafe_mut_cast[True]()
            .unsafe_origin_cast[MutUntrackedOrigin]()
        )
    return parts[part].unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()


@export
def plegma_result_error(
    result: Optional[Pointer[Result, MutUntrackedOrigin]]
) abi("C") -> Optional[Pointer[UInt8, MutUntrackedOrigin]]:
    if not result or len(result.value()[].error) == 0:
        return None
    return result.value()[].error.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()


@export
def plegma_result_free(result: Optional[Pointer[Result, MutUntrackedOrigin]]) abi("C"):
    _unbox(result)


def _upper_letter(c: UInt8) -> UInt8:
    """Uppercases ASCII `a..z`, keeping IUPAC codes intact for `on_reference`."""
    return c - 32 if c >= 0x61 and c <= 0x7A else c


def _raw_reads(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    mut seqs: List[List[UInt8]],
) raises:
    _load_reads[True](count, sequences, lengths, seqs)


def _flank(ptr: Optional[Pointer[UInt8, MutUntrackedOrigin]], length: Int, side: String) raises -> List[UInt8]:
    if length < 0 or length >= _TOO_MANY:
        raise Error(t"{side} flank: length {length}: must be 0 or more, and fewer than {_TOO_MANY}")
    if length > 0 and not ptr:
        raise Error(t"{side} flank: no letters for length {length}")
    var seq = List[UInt8](capacity=length)
    if length > 0:
        var p = ptr.value()
        for i in range(length):
            seq.append(_upper_letter(p[unsafe_offset=i]))
    return seq^


def _poa_graph(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    settings: Settings,
    mut anchor_of: List[Int],
) raises -> Poa:
    var seqs = List[List[UInt8]]()
    var strand_of = List[Int]()
    _reads(count, sequences, lengths, anchors, None, seqs, anchor_of, strand_of)
    var options = _settings(settings.value()) if settings else ConsensusOptions()
    var names = List[String](capacity=len(seqs))
    for r in range(len(seqs)):
        names.append("read_" + String(r))
    if scratch:
        ref s = scratch.value()[]
        return poa_with_scratch(names, seqs, anchor_of, options.poa, Graph(), s.poa, s.aligner)
    return poa(names, seqs, anchor_of, options.poa, Graph())


@export
def plegma_msa_with_scratch(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    try:
        var anchor_of = List[Int]()
        var made = _poa_graph(scratch, count, sequences, lengths, anchors, settings, anchor_of)
        var by_path = made.graph.msa()
        result.parts = List[List[UInt8]](capacity=len(made.shown))
        for p in made.shown:
            result.parts.append(List[UInt8](by_path[p].as_bytes()))
    except e:
        result.parts.clear()
        result.error = List[UInt8](String(e).as_bytes())
        result.error.append(0)
    return _box(result^)


@export
def plegma_msa(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    return plegma_msa_with_scratch(None, count, sequences, lengths, anchors, settings)


@export
def plegma_gfa_with_scratch(
    scratch: Optional[Pointer[ConsensusScratch, MutUntrackedOrigin]],
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    include_consensus: Int32,
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    try:
        var anchor_of = List[Int]()
        var made = _poa_graph(scratch, count, sequences, lengths, anchors, settings, anchor_of)
        var consensus_path = List[Int]()
        if include_consensus != 0 and len(made.graph) > 0:
            var rank = made.graph.node_order()
            var graph_order = List[Int](length=len(rank), fill=0)
            for node in range(len(rank)):
                graph_order[rank[node]] = node
            if len(made.consensus) == 0:
                consensus_path = made.graph.heaviest_path(graph_order, made.shown)
            else:
                var built_anchors = made.anchors.copy() if len(made.anchors) == len(anchor_of) else anchor_of.copy()
                var spanning = List[Int]()
                var f = 0
                for r in range(len(made.shown)):
                    if f < len(made.foreign) and made.foreign[f] == r:
                        f += 1
                        continue
                    if built_anchors[r] == BOTH:
                        spanning.append(made.shown[r])
                if len(spanning) > 0:
                    consensus_path = made.graph.heaviest_path_spanning(graph_order, spanning)
                elif len(made.graph.paths) > 0:
                    for node in made.graph.paths[0]:
                        consensus_path.append(Int(node))
        var text = String()
        write_gfa(made.graph, made.shown, consensus_path, text)
        result.parts.append(List[UInt8](text.as_bytes()))
    except e:
        result.parts.clear()
        result.error = List[UInt8](String(e).as_bytes())
        result.error.append(0)
    return _box(result^)


@export
def plegma_gfa(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    anchors: Values,
    include_consensus: Int32,
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    return plegma_gfa_with_scratch(None, count, sequences, lengths, anchors, include_consensus, settings)


@export
def plegma_ref_msa(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    left_flank: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    left_flank_length: Int,
    right_flank: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    right_flank_length: Int,
    settings: Settings,
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    try:
        var seqs = List[List[UInt8]]()
        _raw_reads(count, sequences, lengths, seqs)
        var options = _settings(settings.value()) if settings else ConsensusOptions()
        var flanks = List[List[UInt8]]()
        var has_left = True if (left_flank or left_flank_length != 0) else False
        var has_right = True if (right_flank or right_flank_length != 0) else False
        if has_left != has_right:
            raise Error("plegma_ref_msa: both left_flank and right_flank must be given, or neither")
        if has_left:
            flanks.append(_flank(left_flank, left_flank_length, "left"))
            flanks.append(_flank(right_flank, right_flank_length, "right"))
        result.parts = on_reference(
            seqs,
            asm5_costs(),
            options.poa.threads,
            pgrealign_costs(),
            flanks,
        )
    except e:
        result.parts.clear()
        result.error = List[UInt8](String(e).as_bytes())
        result.error.append(0)
    return _box(result^)


@fieldwise_init
struct RefOptions(ImplicitlyCopyable, TrivialRegisterPassable):
    """Matches `plegma_ref_options` in `capi/plegma.h` field for field."""

    var size: UInt32
    var preset: Int32
    var match_score: Int32
    var mismatch: Int32
    var gap_open1: Int32
    var gap_extend1: Int32
    var gap_open2: Int32
    var gap_extend2: Int32
    var fallback: Int32
    var fragment_global: Int32
    var threads: Int32
    var reserved: Int32
    var max_memory: Int
    var max_exact_cells: Int


@export
def plegma_ref_options_init(options: Optional[Pointer[RefOptions, MutUntrackedOrigin]]) abi("C"):
    if not options:
        return
    options.value()[] = RefOptions(
        size=UInt32(size_of[RefOptions]()),
        preset=0,
        match_score=0,
        mismatch=0,
        gap_open1=0,
        gap_extend1=0,
        gap_open2=0,
        gap_extend2=0,
        fallback=1,
        fragment_global=1,
        threads=1,
        reserved=0,
        max_memory=0,
        max_exact_cells=0,
    )


def _read_ref_options(ptr: Optional[Pointer[RefOptions, MutUntrackedOrigin]]) -> RefOptions:
    var out = RefOptions(
        size=UInt32(size_of[RefOptions]()),
        preset=0,
        match_score=0,
        mismatch=0,
        gap_open1=0,
        gap_extend1=0,
        gap_open2=0,
        gap_extend2=0,
        fallback=1,
        fragment_global=1,
        threads=1,
        reserved=0,
        max_memory=0,
        max_exact_cells=0,
    )
    if not ptr:
        return out
    var raw = ptr.value().unsafe_bitcast[UInt8]()
    var dst = Pointer(to=out).unsafe_bitcast[UInt8]()
    var given = Int(ptr.value()[].size)
    var n = min(given, size_of[RefOptions]()) if given > 0 else size_of[RefOptions]()
    for i in range(n):
        dst[unsafe_offset=i] = raw[unsafe_offset=i]
    return out


@export
def plegma_ref_msa_ex(
    count: Int,
    sequences: Sequences,
    lengths: Lengths,
    fragment_count: Int,
    fragments: Sequences,
    fragment_lengths: Lengths,
    fragment_sides: Values,
    left_flank: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    left_flank_length: Int,
    right_flank: Optional[Pointer[UInt8, MutUntrackedOrigin]],
    right_flank_length: Int,
    options: Optional[Pointer[RefOptions, MutUntrackedOrigin]],
) abi("C") -> Pointer[Result, MutUntrackedOrigin]:
    var result = Result()
    try:
        var seqs = List[List[UInt8]]()
        _raw_reads(count, sequences, lengths, seqs)
        var frags = List[List[UInt8]]()
        var sides = List[Int]()
        if fragment_count < 0 or fragment_count >= _TOO_MANY:
            raise Error(t"plegma_ref_msa_ex: fragment_count {fragment_count} out of range")
        if fragment_count > 0:
            _raw_reads(fragment_count, fragments, fragment_lengths, frags)
            if not fragment_sides:
                raise Error("plegma_ref_msa_ex: fragment_sides is NULL")
            var sp = fragment_sides.value()
            for k in range(fragment_count):
                var s = Int(sp[unsafe_offset=k])
                if s != FRAG_LEFT and s != FRAG_RIGHT and s != FRAG_INTERNAL:
                    raise Error(t"plegma_ref_msa_ex: invalid fragment side {s} at index {k}")
                sides.append(s)
        var opts = _read_ref_options(options)
        if opts.threads < 1:
            raise Error(t"plegma_ref_msa_ex: threads {opts.threads}, must be at least 1")
        var flanks = List[List[UInt8]]()
        var has_left = True if (left_flank or left_flank_length != 0) else False
        var has_right = True if (right_flank or right_flank_length != 0) else False
        if has_left != has_right:
            raise Error("plegma_ref_msa_ex: both left_flank and right_flank must be given, or neither")
        if has_left:
            flanks.append(_flank(left_flank, left_flank_length, "left"))
            flanks.append(_flank(right_flank, right_flank_length, "right"))
        var costs: Costs
        var fb: Optional[Costs] = None
        var ambig_cost = -1
        if opts.mismatch > 0:
            costs = costs_from_scores(
                Int(opts.match_score),
                Int(opts.mismatch),
                Int(opts.gap_open1),
                Int(opts.gap_extend1),
                Int(opts.gap_open2),
                Int(opts.gap_extend2),
            )
            ambig_cost = ambig_cost_from_scores(Int(opts.match_score))
            if opts.fallback != 0 and opts.preset == 0:
                fb = pgrealign_costs()
        elif opts.preset == 1:
            costs = pgrealign_costs()
            ambig_cost = PGREALIGN_AMBIG_COST
        elif opts.preset == 0:
            costs = asm5_costs()
            if opts.fallback != 0:
                fb = pgrealign_costs()
        else:
            raise Error(t"plegma_ref_msa_ex: unknown preset {opts.preset}")
        var max_mem = opts.max_memory if opts.max_memory > 0 else REFERENCE_MEMORY
        var max_cells = max(0, opts.max_exact_cells)
        if fragment_count == 0:
            result.parts = on_reference(
                seqs,
                costs,
                Int(opts.threads),
                fb,
                flanks,
                max_memory=max_mem,
                max_exact_cells=max_cells,
                ambig_cost=ambig_cost,
            )
        else:
            var out = on_reference_with_fragments(
                seqs,
                frags,
                sides,
                costs,
                Int(opts.threads),
                fb,
                flanks,
                fragment_global=(opts.fragment_global != 0),
                max_memory=max_mem,
                max_exact_cells=max_cells,
                ambig_cost=ambig_cost,
            )
            var total = len(out[0]) + len(out[1])
            result.parts = List[List[UInt8]](capacity=total)
            for i in range(len(out[0])):
                result.parts.append(out[0][i].copy())
            for i in range(len(out[1])):
                result.parts.append(out[1][i].copy())
    except e:
        result.parts.clear()
        result.error = List[UInt8](String(e).as_bytes())
        result.error.append(0)
    return _box(result^)
