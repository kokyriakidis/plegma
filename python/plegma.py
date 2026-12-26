"""plegma from Python: the consensus of a read set (a local assembly's, between two anchors) through plegma's C API
(build/libplegma.so, `pixi run build-capi`), with ctypes alone.

    import plegma
    model = plegma.Model.load("HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv")  # optional
    parts = plegma.consensus(["ACGT...", "ACGT..."], anchors=["both", "left"], strands=[0, 1], model=model,
                             pinned=False)
    two = plegma.clustered_consensus(reads, model=model, max_clusters=2, min_freq=0.25, pinned=False)
    two.consensus, two.members, two.placements[0].cigar   # haplotypes, their reads, each read's alignment

The library is found at $PLEGMA_LIBRARY, else at ../build/libplegma.so beside this file. Calls are re-entrant, whatever
threads each asks for, and a model is read-only once made, so threads may share one. Failures raise plegma.Error.
"""

import ctypes
import os

__all__ = [
    "Error",
    "Model",
    "Scratch",
    "Clustered",
    "Placement",
    "consensus",
    "clustered_consensus",
    "phased_consensus",
    "msa",
    "gfa",
    "ref_msa",
    "ref_msa_with_fragments",
    "REF_PRESET_ASM5",
    "REF_PRESET_PGREALIGN",
    "FRAG_LEFT",
    "FRAG_RIGHT",
    "FRAG_INTERNAL",
    "consensus_batch",
    "clustered_consensus_batch",
    "phased_consensus_batch",
    "version",
    "BOTH",
    "LEFT",
    "RIGHT",
    "INSIDE",
    "FORWARD",
    "REVERSE",
    "UNKNOWN",
    "ORDER_INPUT",
    "ORDER_GUIDE",
    "ORDER_LONGEST",
    "MODE_GLOBAL",
    "MODE_LOCAL",
    "MODE_EXTENSION",
]

BOTH, LEFT, RIGHT, INSIDE = 0, 1, 2, 3
FORWARD, REVERSE, UNKNOWN = 0, 1, 2
ORDER_INPUT, ORDER_GUIDE, ORDER_LONGEST = 0, 1, 2
MODE_GLOBAL, MODE_LOCAL, MODE_EXTENSION = 0, 1, 2
REF_PRESET_ASM5, REF_PRESET_PGREALIGN = 0, 1
FRAG_LEFT, FRAG_RIGHT, FRAG_INTERNAL = 0, 1, 2
_ANCHORS = {"both": BOTH, "left": LEFT, "right": RIGHT, "inside": INSIDE}
_FRAG_SIDES = {"left": FRAG_LEFT, "right": FRAG_RIGHT, "internal": FRAG_INTERNAL}
_REF_PRESETS = {"asm5": REF_PRESET_ASM5, "pgrealign": REF_PRESET_PGREALIGN}


class Error(RuntimeError):
    """A plegma call that failed, with the library's message."""


class _Options(ctypes.Structure):
    """plegma_options (capi/plegma.h)."""

    _fields_ = [
        ("size", ctypes.c_uint32),
        ("polish_rounds", ctypes.c_int32),
        ("likely_rounds", ctypes.c_int32),
        ("pinned", ctypes.c_int32),
        ("min_cover", ctypes.c_int32),
        ("match", ctypes.c_int32),
        ("mismatch", ctypes.c_int32),
        ("gap_open1", ctypes.c_int32),
        ("gap_extend1", ctypes.c_int32),
        ("gap_open2", ctypes.c_int32),
        ("gap_extend2", ctypes.c_int32),
        ("band_b", ctypes.c_int32),
        ("band_f", ctypes.c_float),
        ("band_max", ctypes.c_int32),
        ("noise_run", ctypes.c_int32),
        ("two_lengths_db", ctypes.c_float),
        ("threads", ctypes.c_int32),
        ("batch_size", ctypes.c_int32),
        ("strand", ctypes.c_int32),
        ("order", ctypes.c_int32),
        ("mode", ctypes.c_int32),
    ]


_OPTION_NAMES = [name for name, _ in _Options._fields_ if name != "size"]
_INT_OPTION_NAMES = {name for name, ctype in _Options._fields_ if ctype is ctypes.c_int32}


class _RefOptions(ctypes.Structure):
    """plegma_ref_options (capi/plegma.h)."""

    _fields_ = [
        ("size", ctypes.c_uint32),
        ("preset", ctypes.c_int32),
        ("match", ctypes.c_int32),
        ("mismatch", ctypes.c_int32),
        ("gap_open1", ctypes.c_int32),
        ("gap_extend1", ctypes.c_int32),
        ("gap_open2", ctypes.c_int32),
        ("gap_extend2", ctypes.c_int32),
        ("fallback", ctypes.c_int32),
        ("fragment_global", ctypes.c_int32),
        ("threads", ctypes.c_int32),
        ("reserved", ctypes.c_int32),
        ("max_memory", ctypes.c_size_t),
        ("max_exact_cells", ctypes.c_size_t),
    ]


class _Placement(ctypes.Structure):
    """plegma_placement (capi/plegma.h)."""

    _fields_ = [
        ("cluster", ctypes.c_int64),
        ("cost", ctypes.c_int64),
        ("consensus_start", ctypes.c_int64),
        ("consensus_end", ctypes.c_int64),
        ("read_start", ctypes.c_int64),
        ("read_end", ctypes.c_int64),
    ]


class _Locus(ctypes.Structure):
    """plegma_locus (capi/plegma.h)."""

    _fields_ = [
        ("count", ctypes.c_size_t),
        ("sequences", ctypes.POINTER(ctypes.c_char_p)),
        ("lengths", ctypes.POINTER(ctypes.c_size_t)),
        ("anchors", ctypes.POINTER(ctypes.c_int32)),
        ("strands", ctypes.POINTER(ctypes.c_int32)),
        ("haplotypes", ctypes.POINTER(ctypes.c_int32)),
    ]


def _library():
    path = os.environ.get("PLEGMA_LIBRARY")
    if not path:
        bundled = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "build", "libplegma.so")
        path = bundled if os.path.exists(bundled) else "libplegma.so"
    lib = ctypes.CDLL(path)
    p = ctypes.c_void_p
    lib.plegma_version.restype = ctypes.c_char_p
    lib.plegma_version.argtypes = []
    lib.plegma_options_init.restype = None
    lib.plegma_options_init.argtypes = [ctypes.POINTER(_Options)]
    lib.plegma_options_init_sized.restype = None
    lib.plegma_options_init_sized.argtypes = [ctypes.POINTER(_Options), ctypes.c_size_t]
    lib.plegma_model_load.restype = p
    lib.plegma_model_load.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t]
    lib.plegma_model_parse.restype = p
    lib.plegma_model_parse.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_char_p, ctypes.c_size_t]
    lib.plegma_model_free.restype = None
    lib.plegma_model_free.argtypes = [p]
    lib.plegma_scratch_create.restype = p
    lib.plegma_scratch_create.argtypes = []
    lib.plegma_scratch_free.restype = None
    lib.plegma_scratch_free.argtypes = [p]
    reads_args = [
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.POINTER(ctypes.c_size_t),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int32),
    ]
    lib.plegma_consensus.restype = p
    lib.plegma_consensus.argtypes = reads_args + [p, ctypes.POINTER(_Options)]
    lib.plegma_consensus_with_scratch.restype = p
    lib.plegma_consensus_with_scratch.argtypes = [p] + reads_args + [p, ctypes.POINTER(_Options)]
    lib.plegma_clustered_consensus.restype = p
    lib.plegma_clustered_consensus.argtypes = reads_args + [p, ctypes.POINTER(_Options), ctypes.c_int32, ctypes.c_float]
    lib.plegma_clustered_consensus_with_scratch.restype = p
    lib.plegma_clustered_consensus_with_scratch.argtypes = (
        [p] + reads_args + [p, ctypes.POINTER(_Options), ctypes.c_int32, ctypes.c_float]
    )
    lib.plegma_phased_consensus.restype = p
    lib.plegma_phased_consensus.argtypes = reads_args + [ctypes.POINTER(ctypes.c_int32), p, ctypes.POINTER(_Options)]
    lib.plegma_phased_consensus_with_scratch.restype = p
    lib.plegma_phased_consensus_with_scratch.argtypes = (
        [p] + reads_args + [ctypes.POINTER(ctypes.c_int32), p, ctypes.POINTER(_Options)]
    )
    lib.plegma_consensus_batch.restype = None
    lib.plegma_consensus_batch.argtypes = [
        ctypes.c_size_t,
        ctypes.POINTER(_Locus),
        p,
        ctypes.POINTER(_Options),
        ctypes.POINTER(p),
    ]
    lib.plegma_clustered_consensus_batch.restype = None
    lib.plegma_clustered_consensus_batch.argtypes = [
        ctypes.c_size_t,
        ctypes.POINTER(_Locus),
        p,
        ctypes.POINTER(_Options),
        ctypes.c_int32,
        ctypes.c_float,
        ctypes.POINTER(p),
    ]
    lib.plegma_phased_consensus_batch.restype = None
    lib.plegma_phased_consensus_batch.argtypes = [
        ctypes.c_size_t,
        ctypes.POINTER(_Locus),
        p,
        ctypes.POINTER(_Options),
        ctypes.POINTER(p),
    ]
    lib.plegma_result_members.restype = ctypes.c_size_t
    lib.plegma_result_members.argtypes = [p, ctypes.c_size_t, ctypes.POINTER(ctypes.POINTER(ctypes.c_int32))]
    lib.plegma_msa_with_scratch.restype = p
    lib.plegma_msa_with_scratch.argtypes = [
        p,
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.POINTER(ctypes.c_size_t),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(_Options),
    ]
    lib.plegma_gfa_with_scratch.restype = p
    lib.plegma_gfa_with_scratch.argtypes = [
        p,
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.POINTER(ctypes.c_size_t),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32,
        ctypes.POINTER(_Options),
    ]
    lib.plegma_ref_msa.restype = p
    lib.plegma_ref_msa.argtypes = [
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.POINTER(ctypes.c_size_t),
        ctypes.c_char_p,
        ctypes.c_size_t,
        ctypes.c_char_p,
        ctypes.c_size_t,
        ctypes.POINTER(_Options),
    ]
    lib.plegma_ref_options_init.restype = None
    lib.plegma_ref_options_init.argtypes = [ctypes.POINTER(_RefOptions)]
    lib.plegma_ref_msa_ex.restype = p
    lib.plegma_ref_msa_ex.argtypes = [
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.POINTER(ctypes.c_size_t),
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.POINTER(ctypes.c_size_t),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_char_p,
        ctypes.c_size_t,
        ctypes.c_char_p,
        ctypes.c_size_t,
        ctypes.POINTER(_RefOptions),
    ]
    lib.plegma_result_cigar.restype = ctypes.c_char_p
    lib.plegma_result_cigar.argtypes = [p, ctypes.c_size_t, ctypes.POINTER(_Placement)]
    lib.plegma_result_joined.restype = ctypes.c_int32
    lib.plegma_result_joined.argtypes = [p, ctypes.c_size_t]
    lib.plegma_result_margin.restype = ctypes.c_int64
    lib.plegma_result_margin.argtypes = [p, ctypes.c_size_t]
    lib.plegma_result_reversed.restype = ctypes.c_int32
    lib.plegma_result_reversed.argtypes = [p, ctypes.c_size_t]
    lib.plegma_result_parts.restype = ctypes.c_size_t
    lib.plegma_result_parts.argtypes = [p]
    lib.plegma_result_sequence.restype = ctypes.POINTER(ctypes.c_char)
    lib.plegma_result_sequence.argtypes = [p, ctypes.c_size_t, ctypes.POINTER(ctypes.c_size_t)]
    lib.plegma_result_error.restype = ctypes.c_char_p
    lib.plegma_result_error.argtypes = [p]
    lib.plegma_result_free.restype = None
    lib.plegma_result_free.argtypes = [p]
    return lib


_lib = _library()


def version():
    """The library's version, "major.minor.patch"."""
    return _lib.plegma_version().decode()


class Model:
    """A homopolymer model (shasta2's csv), read-only once made: `Model.load(path)` or `Model.parse(text)`."""

    def __init__(self, handle):
        self._handle = handle
        self._free = _lib.plegma_model_free

    @classmethod
    def load(cls, path):
        error = ctypes.create_string_buffer(512)
        handle = _lib.plegma_model_load(os.fsencode(path), error, len(error))
        if not handle:
            raise Error(error.value.decode(errors="replace"))
        return cls(handle)

    @classmethod
    def parse(cls, text):
        data = text.encode() if isinstance(text, str) else bytes(text)
        error = ctypes.create_string_buffer(512)
        handle = _lib.plegma_model_parse(data, len(data), error, len(error))
        if not handle:
            raise Error(error.value.decode(errors="replace"))
        return cls(handle)

    def close(self):
        handle, self._handle = self._handle, None
        if handle:
            self._free(handle)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __del__(self):
        self.close()


class Scratch:
    """Reusable scratch buffers for consensus calls (one per thread; use as a context manager or call `close()`)."""

    def __init__(self):
        self._handle = _lib.plegma_scratch_create()
        self._free = _lib.plegma_scratch_free

    def close(self):
        handle, self._handle = self._handle, None
        if handle:
            self._free(handle)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __del__(self):
        self.close()


def _anchor(value):
    if isinstance(value, str):
        if value.lower() not in _ANCHORS:
            raise ValueError(f"anchor {value!r}: not 'both', 'left', 'right' or 'inside'")
        return _ANCHORS[value.lower()]
    return int(value)


def _int32(value, what):
    """`value` if a C int32_t holds it; ctypes would wrap it silently (2**32 read as 0)."""
    if not -(2**31) <= value < 2**31:
        raise ValueError(f"{what} {value}: out of a 32-bit integer's range")
    return value


def _int32s(values, what):
    return (ctypes.c_int32 * len(values))(*[_int32(int(v), what) for v in values])


def _handle_of(obj, what):
    if obj is None:
        return None
    if not hasattr(obj, "_handle"):
        raise TypeError(f"expected {what} or None, got {type(obj).__name__}")
    if obj._handle is None:
        raise ValueError(f"{what} is closed")
    return obj._handle


def _build_settings(options, caller):
    settings = _Options()
    _lib.plegma_options_init_sized(ctypes.byref(settings), ctypes.sizeof(settings))
    for name, value in options.items():
        if name not in _OPTION_NAMES:
            raise TypeError(f"{caller}() got an unexpected option {name!r}")
        value = int(value) if name in ("pinned", "strand") else value
        if name in _INT_OPTION_NAMES and isinstance(value, int):
            _int32(value, name)
        setattr(settings, name, value)
    return settings


class _Reads:
    """The arguments every consensus call takes, as the C API takes them (kept alive while the call runs)."""

    def __init__(self, reads, anchors, strands, model, options, caller, build_settings=True):
        letters = [r.encode() if isinstance(r, str) else bytes(r) for r in reads]
        self.count = len(letters)
        if anchors is not None and len(anchors) != self.count:
            raise ValueError(f"{len(anchors)} anchors for {self.count} reads")
        if strands is not None and len(strands) != self.count:
            raise ValueError(f"{len(strands)} strands for {self.count} reads")
        self.settings = _build_settings(options, caller) if build_settings else None
        self.sequences = (ctypes.c_char_p * self.count)(*letters)
        self.lengths = (ctypes.c_size_t * self.count)(*[len(s) for s in letters])
        self.anchors = None if anchors is None else _int32s([_anchor(a) for a in anchors], "anchor")
        self.strands = None if strands is None else _int32s([UNKNOWN if s is None else int(s) for s in strands], "strand")
        self.model = _handle_of(model, "Model")

    def head(self):
        return (self.count, self.sequences, self.lengths, self.anchors, self.strands)


def _parts(result):
    error = _lib.plegma_result_error(result)
    if error:
        raise Error(error.decode(errors="replace"))
    parts = []
    for part in range(_lib.plegma_result_parts(result)):
        length = ctypes.c_size_t(0)
        data = _lib.plegma_result_sequence(result, part, ctypes.byref(length))
        parts.append(ctypes.string_at(data, length.value).decode() if length.value else "")
    return parts


def consensus(reads, anchors=None, strands=None, model=None, scratch=None, **options):
    """The consensus of `reads` (str or bytes; A, C, G, T), as `plegma poa -r 0` writes it: a list of one sequence,
    or of the left and the right side when no read spans both anchors and the two could not be joined.

    anchors: per read "both", "left" or "right" (or BOTH, LEFT, RIGHT); None: all spanning. strands: per read 0, 1
    or None (unknown), for the homopolymer model; None: all unknown. model: a Model. scratch: an optional Scratch
    reused across calls. options: plegma_options' fields by name (polish_rounds, likely_rounds, pinned, min_cover,
    match, mismatch, gap_open1, gap_extend1, gap_open2, gap_extend2, band_b, band_f, band_max, noise_run,
    two_lengths_db, threads, batch_size; see capi/plegma.h), plegma poa's defaults otherwise.
    """
    given = _Reads(reads, anchors, strands, model, options, "consensus")
    scratch_h = _handle_of(scratch, "Scratch")
    result = _lib.plegma_consensus_with_scratch(scratch_h, *given.head(), given.model, ctypes.byref(given.settings))
    try:
        return _parts(result)
    finally:
        _lib.plegma_result_free(result)


class Placement:
    """A read's alignment to its cluster's consensus: the cluster, the alignment's cost (twice the options' scores,
    see capi/plegma.h), the consensus letters consensus_start ..< consensus_end and the read letters
    read_start ..< read_end it covers, and its CIGAR (=, X, I a letter the read has and the consensus not, D one the
    consensus has and the read not)."""

    __slots__ = (
        "cluster",
        "cost",
        "consensus_start",
        "consensus_end",
        "read_start",
        "read_end",
        "cigar",
        "margin",
        "reversed",
    )

    def __init__(self, raw, cigar, margin=0, reversed=False):
        self.cluster = raw.cluster
        self.cost = raw.cost
        self.consensus_start = raw.consensus_start
        self.consensus_end = raw.consensus_end
        self.read_start = raw.read_start
        self.read_end = raw.read_end
        self.cigar = cigar
        self.margin = margin
        self.reversed = reversed

    def __repr__(self):
        return (
            f"Placement(cluster={self.cluster}, cost={self.cost}, consensus={self.consensus_start}:"
            f"{self.consensus_end}, read={self.read_start}:{self.read_end}, cigar={self.cigar!r})"
        )


class Clustered:
    """Several consensus sequences of one read set: `consensus` (one per cluster), `members` (each cluster's reads,
    input indices, ascending) and `placements` (one Placement per read, in input order)."""

    __slots__ = ("consensus", "members", "joined", "placements")

    def __init__(self, result, count):
        self.consensus = _parts(result)
        self.members = []
        self.joined = []
        for part in range(len(self.consensus)):
            ids = ctypes.POINTER(ctypes.c_int32)()
            n = _lib.plegma_result_members(result, part, ctypes.byref(ids))
            self.members.append(list(ids[:n]) if n > 0 else [])
            self.joined.append(bool(_lib.plegma_result_joined(result, part)))
        self.placements = []
        for read in range(count):
            raw = _Placement()
            cigar = _lib.plegma_result_cigar(result, read, ctypes.byref(raw))
            if cigar is None:
                raw.cluster = -1
            margin = _lib.plegma_result_margin(result, read)
            rev = bool(_lib.plegma_result_reversed(result, read))
            self.placements.append(Placement(raw, cigar.decode() if cigar is not None else "", margin, rev))

    def __repr__(self):
        return f"Clustered({len(self.consensus)} clusters, {[len(m) for m in self.members]} reads)"


def clustered_consensus(
    reads, anchors=None, strands=None, model=None, max_clusters=2, min_freq=0.25, scratch=None, **options
):
    """Several consensus sequences of `reads` (haplotypes, as a diploid caller asks abPOA's -d for): at most
    `max_clusters`, each the consensus of the reads nearest it, a cluster with under `min_freq` of the reads joining
    another. Reads, anchors (also "inside": a read on neither anchor, aligned within a cluster's consensus), strands,
    model, scratch and options as `consensus` takes them. A Clustered."""
    max_c = _int32(int(max_clusters), "max_clusters")
    given = _Reads(reads, anchors, strands, model, options, "clustered_consensus")
    scratch_h = _handle_of(scratch, "Scratch")
    result = _lib.plegma_clustered_consensus_with_scratch(
        scratch_h, *given.head(), given.model, ctypes.byref(given.settings), max_c, float(min_freq)
    )
    try:
        return Clustered(result, given.count)
    finally:
        _lib.plegma_result_free(result)


def phased_consensus(reads, haplotypes, anchors=None, strands=None, model=None, scratch=None, **options):
    """The two haplotypes' consensus sequences of reads already phased: `haplotypes` per read 0 or 1 (-1 or None:
    neither, which builds on the haplotype whose letters it carries where the two differ, on both where it covers no
    such place, on neither where it carries as many of each, and is placed where it fits best). Where the two differ
    only by homopolymer lengths and a model is given, each such run is decided on both haplotypes' reads (their own
    lengths only when that explains the reads `two_lengths_db` better). Other arguments as `clustered_consensus`.
    A Clustered of two clusters."""
    given = _Reads(reads, anchors, strands, model, options, "phased_consensus")
    if len(haplotypes) != given.count:
        raise ValueError(f"{len(haplotypes)} haplotypes for {given.count} reads")
    haps = _int32s([-1 if h is None else int(h) for h in haplotypes], "haplotype")
    scratch_h = _handle_of(scratch, "Scratch")
    result = _lib.plegma_phased_consensus_with_scratch(
        scratch_h, *given.head(), haps, given.model, ctypes.byref(given.settings)
    )
    try:
        return Clustered(result, given.count)
    finally:
        _lib.plegma_result_free(result)


def _pack_batch(reads_batch, anchors_batch, strands_batch, haplotypes_batch, model, options, caller):
    n = len(reads_batch)
    if anchors_batch is not None and len(anchors_batch) != n:
        raise ValueError(f"{len(anchors_batch)} anchor lists for {n} loci")
    if strands_batch is not None and len(strands_batch) != n:
        raise ValueError(f"{len(strands_batch)} strand lists for {n} loci")
    if haplotypes_batch is not None and len(haplotypes_batch) != n:
        raise ValueError(f"{len(haplotypes_batch)} haplotype lists for {n} loci")
    model_h = _handle_of(model, "Model")
    settings = _build_settings(options, caller)
    kept = []
    loci = (_Locus * n)()
    for i in range(n):
        anc = None if anchors_batch is None else anchors_batch[i]
        st = None if strands_batch is None else strands_batch[i]
        g = _Reads(reads_batch[i], anc, st, model, {}, caller, build_settings=False)
        haps = None
        if haplotypes_batch is not None:
            if len(haplotypes_batch[i]) != g.count:
                raise ValueError(f"{len(haplotypes_batch[i])} haplotypes for {g.count} reads")
            haps = _int32s([-1 if h is None else int(h) for h in haplotypes_batch[i]], "haplotype")
        kept.append((g, haps))
        loci[i] = _Locus(g.count, g.sequences, g.lengths, g.anchors, g.strands, haps)
    return n, loci, kept, model_h, settings


def consensus_batch(reads_batch, anchors_batch=None, strands_batch=None, model=None, **options):
    """Runs `consensus` across multiple independent loci in parallel over `threads`, reusing one scratch per worker."""
    n, loci, kept, model_h, settings = _pack_batch(
        reads_batch, anchors_batch, strands_batch, None, model, options, "consensus_batch"
    )
    if n == 0:
        return []
    raw = (ctypes.c_void_p * n)()
    _lib.plegma_consensus_batch(n, loci, model_h, ctypes.byref(settings), raw)
    try:
        return [_parts(raw[i]) for i in range(n)]
    finally:
        for i in range(n):
            if raw[i]:
                _lib.plegma_result_free(raw[i])


def clustered_consensus_batch(
    reads_batch, anchors_batch=None, strands_batch=None, model=None, max_clusters=2, min_freq=0.25, **options
):
    """Runs `clustered_consensus` across multiple independent loci in parallel over `threads`."""
    max_c = _int32(int(max_clusters), "max_clusters")
    n, loci, kept, model_h, settings = _pack_batch(
        reads_batch, anchors_batch, strands_batch, None, model, options, "clustered_consensus_batch"
    )
    if n == 0:
        return []
    raw = (ctypes.c_void_p * n)()
    _lib.plegma_clustered_consensus_batch(
        n, loci, model_h, ctypes.byref(settings), max_c, float(min_freq), raw
    )
    try:
        return [Clustered(raw[i], kept[i][0].count) for i in range(n)]
    finally:
        for i in range(n):
            if raw[i]:
                _lib.plegma_result_free(raw[i])


def phased_consensus_batch(
    reads_batch, haplotypes_batch, anchors_batch=None, strands_batch=None, model=None, **options
):
    """Runs `phased_consensus` across multiple independent loci in parallel over `threads`."""
    n, loci, kept, model_h, settings = _pack_batch(
        reads_batch, anchors_batch, strands_batch, haplotypes_batch, model, options, "phased_consensus_batch"
    )
    if n == 0:
        return []
    raw = (ctypes.c_void_p * n)()
    _lib.plegma_phased_consensus_batch(n, loci, model_h, ctypes.byref(settings), raw)
    try:
        return [Clustered(raw[i], kept[i][0].count) for i in range(n)]
    finally:
        for i in range(n):
            if raw[i]:
                _lib.plegma_result_free(raw[i])



def msa(reads, anchors=None, scratch=None, **options):
    """Partial-order multiple sequence alignment (`plegma poa -r 1`): requires anchors in ("both", "left", "right").
    Returns one equal-length aligned row ('-' in skipped columns) per read."""
    given = _Reads(reads, anchors, None, None, options, "msa")
    scratch_h = _handle_of(scratch, "Scratch")
    result = _lib.plegma_msa_with_scratch(
        scratch_h, given.count, given.sequences, given.lengths, given.anchors, ctypes.byref(given.settings)
    )
    try:
        return _parts(result)
    finally:
        _lib.plegma_result_free(result)


def gfa(reads, anchors=None, include_consensus=False, scratch=None, **options):
    """Partial-order graph as GFA 1.0 text (`plegma poa -r 3` / `-r 4`): requires anchors in ("both", "left", "right")."""
    given = _Reads(reads, anchors, None, None, options, "gfa")
    scratch_h = _handle_of(scratch, "Scratch")
    result = _lib.plegma_gfa_with_scratch(
        scratch_h,
        given.count,
        given.sequences,
        given.lengths,
        given.anchors,
        int(bool(include_consensus)),
        ctypes.byref(given.settings),
    )
    try:
        parts = _parts(result)
        return parts[0] if parts else ""
    finally:
        _lib.plegma_result_free(result)


def _build_ref_options(preset=None, scores=None, fallback=None, fragment_global=True, max_exact_cells=0, max_memory=0, threads=1):
    opts = _RefOptions()
    _lib.plegma_ref_options_init(ctypes.byref(opts))
    if preset is not None:
        if isinstance(preset, str):
            if preset not in _REF_PRESETS:
                raise ValueError(f"unknown ref preset {preset!r}: expected 'asm5' or 'pgrealign'")
            opts.preset = _REF_PRESETS[preset]
        else:
            opts.preset = int(preset)
    if scores is not None:
        if len(scores) == 4:
            m, x, o1, e1 = scores
            o2, e2 = 0, 0
        elif len(scores) == 6:
            m, x, o1, e1, o2, e2 = scores
        else:
            raise ValueError("scores must be (match, mismatch, open1, extend1[, open2, extend2])")
        opts.match, opts.mismatch = int(m), int(x)
        opts.gap_open1, opts.gap_extend1 = int(o1), int(e1)
        opts.gap_open2, opts.gap_extend2 = int(o2), int(e2)
        if fallback is None:
            opts.fallback = 0
    if fallback is not None:
        opts.fallback = 1 if fallback else 0
    opts.fragment_global = 1 if fragment_global else 0
    opts.threads = int(threads)
    opts.max_memory = int(max_memory)
    opts.max_exact_cells = int(max_exact_cells)
    return opts


def _pack_flanks(flanks):
    if flanks is None:
        return None, 0, None, 0
    flank_pair = list(flanks)
    if len(flank_pair) != 2:
        raise ValueError(f"expected 2 flanks (left, right), got {len(flank_pair)}")
    lb = flank_pair[0].encode() if isinstance(flank_pair[0], str) else bytes(flank_pair[0])
    rb = flank_pair[1].encode() if isinstance(flank_pair[1], str) else bytes(flank_pair[1])
    return ctypes.c_char_p(lb), len(lb), ctypes.c_char_p(rb), len(rb)


def ref_msa(sequences, flanks=None, *, preset=None, scores=None, fallback=None, max_exact_cells=0, max_memory=0, **options):
    """Reference-anchored MSA (`plegma ref`): aligns `sequences[1:]` to `sequences[0]` at asm5 costs (with pgrealign
    fallback when unpinned), `preset='pgrealign'`, or custom `scores=(M, X, O1, E1[, O2, E2])`."""
    letters = [s.encode() if isinstance(s, str) else bytes(s) for s in sequences]
    count = len(letters)
    seqs = (ctypes.c_char_p * count)(*letters)
    lens = (ctypes.c_size_t * count)(*[len(s) for s in letters])
    left_p, left_len, right_p, right_len = _pack_flanks(flanks)
    if preset is None and scores is None and fallback is None and max_exact_cells == 0 and max_memory == 0:
        settings = _build_settings(options, "ref_msa")
        result = _lib.plegma_ref_msa(
            count, seqs, lens, left_p, left_len, right_p, right_len, ctypes.byref(settings)
        )
    else:
        threads = options.pop("threads", 1)
        if options:
            bad = ", ".join(sorted(options))
            raise ValueError(f"unexpected ref_msa option(s): {bad}")
        ref_opts = _build_ref_options(
            preset=preset,
            scores=scores,
            fallback=fallback,
            max_exact_cells=max_exact_cells,
            max_memory=max_memory,
            threads=threads,
        )
        result = _lib.plegma_ref_msa_ex(
            count, seqs, lens, 0, None, None, None, left_p, left_len, right_p, right_len, ctypes.byref(ref_opts)
        )
    try:
        return _parts(result)
    finally:
        _lib.plegma_result_free(result)


def ref_msa_with_fragments(
    alleles,
    fragments,
    flanks=None,
    *,
    preset="pgrealign",
    scores=None,
    fallback=None,
    fragment_global=True,
    max_exact_cells=0,
    max_memory=0,
    threads=1,
):
    """Reference-anchored MSA with native fragment placement and shared insertion slots.
    `fragments` is a sequence of `(seq, side)` where `side` is `'left'`, `'right'`, `'internal'` or `FRAG_*`.
    Returns `(allele_rows, fragment_rows)`."""
    a_bytes = [s.encode() if isinstance(s, str) else bytes(s) for s in alleles]
    n_a = len(a_bytes)
    a_ptrs = (ctypes.c_char_p * n_a)(*a_bytes)
    a_lens = (ctypes.c_size_t * n_a)(*[len(s) for s in a_bytes])
    f_list = list(fragments)
    n_f = len(f_list)
    f_bytes = []
    f_sides = []
    for item in f_list:
        seq, side = item
        f_bytes.append(seq.encode() if isinstance(seq, str) else bytes(seq))
        if isinstance(side, str):
            if side not in _FRAG_SIDES:
                raise ValueError(f"unknown fragment side {side!r}: expected 'left', 'right', or 'internal'")
            f_sides.append(_FRAG_SIDES[side])
        else:
            f_sides.append(int(side))
    f_ptrs = (ctypes.c_char_p * n_f)(*f_bytes) if n_f else None
    f_lens = (ctypes.c_size_t * n_f)(*[len(s) for s in f_bytes]) if n_f else None
    s_arr = (ctypes.c_int32 * n_f)(*f_sides) if n_f else None
    left_p, left_len, right_p, right_len = _pack_flanks(flanks)
    ref_opts = _build_ref_options(
        preset=preset,
        scores=scores,
        fallback=fallback,
        fragment_global=fragment_global,
        max_exact_cells=max_exact_cells,
        max_memory=max_memory,
        threads=threads,
    )
    result = _lib.plegma_ref_msa_ex(
        n_a, a_ptrs, a_lens, n_f, f_ptrs, f_lens, s_arr, left_p, left_len, right_p, right_len, ctypes.byref(ref_opts)
    )
    try:
        parts = _parts(result)
        return parts[:n_a], parts[n_a:]
    finally:
        _lib.plegma_result_free(result)
