"""An empirical model of homopolymer length errors, as shasta2 trains one: the probability P(m | n, base, strand,
left, right) that a read reports a run of `base` m long where it is n long, between the letters `left` and `right`,
the read on `strand`. With it a run's most likely length given the lengths the reads report replaces their vote,
which nanopore reads bias short (shasta2's msa1 repair: on its chr21 assembly two thirds of the errors the plain
consensus makes).

The file is shasta2's csv (conf/HomopolymerModel-*.csv in github.com/paoloshasta/shasta2):

    base,strand,left,right,n,m,count,probability,logProbabilityDb

one line per (base, strand, left, right, n, m); left and right are A, C, G, T or `*` (the row for any flanks, required:
used where the flanks have no row of their own); n from 2; logProbabilityDb is 10 log10 of the probability; the
largest n and m each stand for that length or more. The prior P(n) is the `*` rows' counts per n, pooled over bases
and strands, one added to each n present. Strand 0 is a read as the consensus runs, 1 one reverse-complemented to it;
a read of unknown strand (`STRAND_UNKNOWN`) weighs the two strands' probabilities equally. As in shasta2, an n is
possible where both strands have its row.
"""

from std.math import isfinite, log10
from std.sys import simd_width_of

comptime HEADER = "base,strand,left,right,n,m,count,probability,logProbabilityDb"
comptime STRAND_UNKNOWN = 2
"""A read's strand when its input does not say."""
comptime FLANK_UNKNOWN = 4
"""A run's flank at the consensus's end, or not a letter of ACGT."""
comptime _STRANDS = 2
comptime _BY_N_STRANDS = 3
comptime _FLANKS = 5
comptime MAX_RUN = 200
"""The longest run length (n or m) a model's line may give. shasta2's models stop at 50 (HiFi) to 60 (ONT R10); the
tables are dense in n and m, 3,000 values for each (n, m), so 200 caps a model at about 160 MB where 1,000 let one
line allocate 4 GB."""
comptime _MAX_INTEGER = 1 << 40
"""Integers past this in the csv are malformed (and would wrap)."""
comptime ONE_LETTER_READS = 3
"""The reads `reads_say_one` needs before their lengths say a run is one letter."""


def reads_say_one(lengths: List[Int]) -> Bool:
    """Whether the reads' lengths of a run, at least `ONE_LETTER_READS` of them, put it one letter long at their lower
    median: no run. The model holds no rows under 2, so `most_likely` cannot say 1 and a search over its rows makes the
    run 2 long (HG002 chr20:8,254,476, 42 reads T, written TT); HiFi reads report 1 for a true 2 at 5 in 10,000."""
    # Reads with no length there (-1: they stop short of the run, or hold another letter in it) do not vote: counted,
    # they made a run most reads give 3 one letter long (-1, -1, 1, 1, 3, 3, 3: lower median 1).
    var sorted_lengths = List[Int]()
    for m in lengths:
        if m >= 0:
            sorted_lengths.append(m)
    if len(sorted_lengths) < ONE_LETTER_READS:
        return False
    sort(sorted_lengths)
    return sorted_lengths[(len(sorted_lengths) - 1) // 2] == 1


# The csv's bytes, as constants: `ord` of a literal decodes it at run time.
comptime _A = UInt8(ord("A"))
comptime _C = UInt8(ord("C"))
comptime _G = UInt8(ord("G"))
comptime _T = UInt8(ord("T"))
comptime _STAR = UInt8(ord("*"))
comptime _COMMA = UInt8(ord(","))
comptime _ZERO = UInt8(ord("0"))
comptime _NINE = UInt8(ord("9"))
comptime _MINUS = UInt8(ord("-"))
comptime _PLUS = UInt8(ord("+"))
comptime _POINT = UInt8(ord("."))
comptime _E_LOWER = UInt8(ord("e"))
comptime _E_UPPER = UInt8(ord("E"))
comptime _NEWLINE = UInt8(ord("\n"))
comptime _RETURN = UInt8(ord("\r"))


def _flank(code: UInt8) raises -> Int:
    """A, C, G, T as 0..3, `*` as `FLANK_UNKNOWN`."""
    if code == _A:
        return 0
    if code == _C:
        return 1
    if code == _G:
        return 2
    if code == _T:
        return 3
    if code == _STAR:
        return FLANK_UNKNOWN
    raise Error("homopolymer model: a flank or base not A, C, G, T or *")


struct _Fields:
    """The csv's fields read in place, byte by byte (the model is 200,000 lines; a caller runs plegma once per local
    assembly, so loading it must take milliseconds)."""

    var at: Int
    var end: Int

    def __init__(out self, at: Int, end: Int):
        self.at = at
        self.end = end

    def _done(mut self, bytes: Pointer[UInt8, _]) raises:
        """Past the field's end: a comma, or the line's end on the last field."""
        if self.at < self.end:
            if bytes[unsafe_offset=self.at] != _COMMA:
                raise Error("homopolymer model: a malformed field")
            self.at += 1

    def flank(mut self, bytes: Pointer[UInt8, _]) raises -> Int:
        if self.at >= self.end:
            raise Error("homopolymer model: a line short of fields")
        var got = _flank(bytes[unsafe_offset=self.at])
        self.at += 1
        self._done(bytes)
        return got

    def integer(mut self, bytes: Pointer[UInt8, _]) raises -> Int:
        var got = 0
        var digits = 0
        while self.at < self.end and bytes[unsafe_offset=self.at] >= _ZERO and bytes[unsafe_offset=self.at] <= _NINE:
            got = got * 10 + Int(bytes[unsafe_offset=self.at] - _ZERO)
            self.at += 1
            digits += 1
            if got > _MAX_INTEGER:
                raise Error("homopolymer model: a number out of range")
        if digits == 0:
            raise Error("homopolymer model: a number expected")
        self._done(bytes)
        return got

    def skip(mut self, bytes: Pointer[UInt8, _]) raises:
        while self.at < self.end and bytes[unsafe_offset=self.at] != _COMMA:
            self.at += 1
        self._done(bytes)

    def decimal(mut self, bytes: Pointer[UInt8, _]) raises -> Float64:
        """A decimal number: a sign, digits, a fraction and an exponent, each optional but the digits; its value
        correctly rounded (`atof`, as shasta2's strtod reads it)."""
        var start = self.at
        if self.at < self.end and (bytes[unsafe_offset=self.at] == _MINUS or bytes[unsafe_offset=self.at] == _PLUS):
            self.at += 1
        var digits = self._digits(bytes)
        var point = self.at
        if self.at < self.end and bytes[unsafe_offset=self.at] == _POINT:
            self.at += 1
            digits += self._digits(bytes)
        if digits == 0:
            raise Error("homopolymer model: a number expected")
        var mantissa_end = self.at
        if self.at < self.end and (
            bytes[unsafe_offset=self.at] == _E_LOWER or bytes[unsafe_offset=self.at] == _E_UPPER
        ):
            self.at += 1
            if self.at < self.end and (bytes[unsafe_offset=self.at] == _MINUS or bytes[unsafe_offset=self.at] == _PLUS):
                self.at += 1
            if self._digits(bytes) == 0:
                raise Error("homopolymer model: an exponent without digits")
        # The line's last field: what follows it (a comma, say) is the caller's to refuse.
        if digits <= 15 and self.at == mantissa_end:
            # No exponent and at most 15 digits (the model's every number): the digits as an integer and the power
            # of ten are both exact doubles, so their quotient is the correctly rounded value, as `atof` gives.
            var mantissa = 0
            var scale = 1.0
            for i in range(start, mantissa_end):
                var byte = bytes[unsafe_offset=i]
                if byte >= _ZERO and byte <= _NINE:
                    mantissa = mantissa * 10 + Int(byte - _ZERO)
                    if i > point:
                        scale *= 10.0
            var value = Float64(mantissa) / scale
            return -value if bytes[unsafe_offset=start] == _MINUS else value
        return atof(StringSpan(unsafe_from_utf8=Span(unsafe_ptr=bytes.unsafe_offset(start), length=self.at - start)))

    def _digits(mut self, bytes: Pointer[UInt8, _]) -> Int:
        """How many digits from here, stepped over."""
        var count = 0
        while self.at < self.end and bytes[unsafe_offset=self.at] >= _ZERO and bytes[unsafe_offset=self.at] <= _NINE:
            self.at += 1
            count += 1
        return count


def _parse_csv_row(
    at: Pointer[UInt8, _],
    line_start: Int,
    line_end: Int,
    line_number: Int,
    source: String,
    mut keys: List[Int],
    mut ms: List[Int],
    mut counts: List[Int],
    mut values: List[Float64],
    mut n_count: Int,
    mut m_count: Int,
) raises:
    """Parses and validates one non-empty CSV line into the parallel column lists."""
    var fields = _Fields(line_start, line_end)
    var base = fields.flank(at)
    var strand = fields.integer(at)
    var left = fields.flank(at)
    var right = fields.flank(at)
    var n = fields.integer(at)
    var m = fields.integer(at)
    var count = fields.integer(at)
    fields.skip(at)
    var value = fields.decimal(at)
    if fields.at != line_end:
        raise Error(t"homopolymer model {source}: line {line_number}: 9 fields expected")
    if base == FLANK_UNKNOWN or strand > 1 or n < 2 or not isfinite(value) or value > 0.0:
        raise Error(t"homopolymer model {source}: line {line_number}: out of range")
    if n > MAX_RUN or m > MAX_RUN:
        raise Error(t"homopolymer model {source}: line {line_number}: a run past {MAX_RUN} letters")
    n_count = max(n_count, n + 1)
    m_count = max(m_count, m + 1)
    keys.append((((base * _STRANDS + strand) * _FLANKS + left) * _FLANKS + right) << 16 | n)
    ms.append(m)
    counts.append(count)
    values.append(value)


def _parse_csv_lines(
    bytes: Span[UInt8, _],
    source: String,
    mut keys: List[Int],
    mut ms: List[Int],
    mut counts: List[Int],
    mut values: List[Float64],
    mut n_count: Int,
    mut m_count: Int,
) raises:
    """Validates the CSV header and parses every non-empty row in `bytes`."""
    var line_start = 0
    var line_number = 0
    var at = bytes.unsafe_ptr()
    while line_start < len(bytes):
        var line_end = line_start
        while line_end < len(bytes) and bytes[line_end] != _NEWLINE:
            line_end += 1
        var next = line_end + 1
        if line_end > line_start and bytes[line_end - 1] == _RETURN:
            line_end -= 1
        line_number += 1
        if line_number == 1:
            if String(unsafe_from_utf8=bytes[line_start:line_end]) != HEADER:
                raise Error(t"homopolymer model {source}: not shasta2's csv header")
            line_start = next
            continue
        if line_end > line_start:
            _parse_csv_row(at, line_start, line_end, line_number, source, keys, ms, counts, values, n_count, m_count)
        line_start = next
    if len(keys) == 0:
        raise Error(t"homopolymer model {source}: empty")


struct HomopolymerModel(Copyable, Movable):
    """A homopolymer model read from shasta2's csv (`load` a file, `parse` its text); empty (`loaded` false) by default. Log probabilities in
    dB, as the file writes them."""

    var n_count: Int
    var m_count: Int
    var table: List[Float64]
    """Temporary dense parse buffer, cleared after `_resolve()`."""
    var present: List[Bool]
    """Temporary parse presence buffer, cleared after `_resolve()`."""
    var log_prior: List[Float64]
    var covered: List[Bool]
    """Whether `(base, n)` is in both strands' `*` rows, at `base * n_count + n`."""
    var flank_slot: List[Int32]
    """Indirection from `(base, left, right)` (size 100) to compact flank slot in `by_n` / `start`."""
    var num_slots: Int
    var n_pad: Int
    """`n_count` rounded up to a vector."""
    var by_n: List[Float64]
    """log P(m | n, ...) for every n at once: the row (slot, strand, m) from `_by_n(...)`, n_pad long."""
    var start: List[Float64]
    """Per compact flank `slot` and n: log P(n), or -Float64.max where n is not possible."""

    def __init__(out self):
        self.n_count = 0
        self.m_count = 0
        self.table = List[Float64]()
        self.present = List[Bool]()
        self.log_prior = List[Float64]()
        self.covered = List[Bool]()
        self.flank_slot = List[Int32]()
        self.num_slots = 0
        self.n_pad = 0
        self.by_n = List[Float64]()
        self.start = List[Float64]()

    @staticmethod
    def load(path: String) raises -> HomopolymerModel:
        """The model in shasta2's csv at `path`; every row checked whole, as shasta2 checks it."""
        var text: String
        with open(path, "r") as f:
            text = f.read()
        return HomopolymerModel.parse(text, path)

    @staticmethod
    def parse(text: String, source: String = "text") raises -> HomopolymerModel:
        """The model in `text`, shasta2's csv (a caller holding it in memory, as shasta2 embeds its models); `source`
        names it in errors."""
        var bytes = text.as_bytes()
        # A line is some 30 bytes.
        var lines = len(bytes) // 24 + 1
        var keys = List[Int](capacity=lines)
        var ms = List[Int](capacity=lines)
        var counts = List[Int](capacity=lines)
        var values = List[Float64](capacity=lines)
        var n_count = 0
        var m_count = 0
        _parse_csv_lines(bytes, source, keys, ms, counts, values, n_count, m_count)
        var model = HomopolymerModel()
        var prior = List[Float64](length=n_count, fill=0.0)
        model._populate_tables(source, keys, ms, counts, values, n_count, m_count, prior)
        model._validate_rows(source)
        model.log_prior = model._compute_log_prior(prior)
        model._resolve()
        return model^

    def _populate_tables(
        mut self,
        source: String,
        keys: List[Int],
        ms: List[Int],
        counts: List[Int],
        values: List[Float64],
        n_count: Int,
        m_count: Int,
        mut prior: List[Float64],
    ) raises:
        """Allocates and fills `present`, `table`, and `*`-row `prior` counts from parsed CSV columns."""
        self.n_count = n_count
        self.m_count = m_count
        var rows = 4 * _STRANDS * _FLANKS * _FLANKS * n_count
        self.present = List[Bool](length=rows, fill=False)
        self.table = List[Float64](length=rows * m_count, fill=1.0)
        for k in range(len(keys)):
            var row = (keys[k] >> 16) * n_count + (keys[k] & 0xFFFF)
            self.present[row] = True
            var at = row * m_count + ms[k]
            if self.table[at] <= 0.0:
                raise Error(t"homopolymer model {source}: a line twice")
            self.table[at] = values[k]
            # Any flanks (`*` on both sides): the prior's counts.
            if (keys[k] >> 16) % (_FLANKS * _FLANKS) == FLANK_UNKNOWN * _FLANKS + FLANK_UNKNOWN:
                prior[keys[k] & 0xFFFF] += Float64(counts[k])

    def _validate_rows(self, source: String) raises:
        """Checks every present row is whole, every flank row has its `*` row, and every base/strand has `*` rows."""
        for base in range(4):
            for strand in range(2):
                var any_star = False
                for left in range(_FLANKS):
                    for right in range(_FLANKS):
                        for n in range(self.n_count):
                            if not self.present[self._row(base, strand, left, right, n)]:
                                continue
                            var star = self._row(base, strand, FLANK_UNKNOWN, FLANK_UNKNOWN, n)
                            if left == FLANK_UNKNOWN and right == FLANK_UNKNOWN:
                                any_star = True
                            elif not self.present[star]:
                                raise Error(t"homopolymer model {source}: a flanks' row without its * row")
                            var at = self._at(base, strand, left, right, n)
                            for m in range(self.m_count):
                                if self.table[at + m] > 0.0:
                                    raise Error(t"homopolymer model {source}: a row missing a line")
                if not any_star:
                    raise Error(t"homopolymer model {source}: a base and strand without * rows")

    def _compute_log_prior(self, mut prior: List[Float64]) -> List[Float64]:
        """Adds one pseudocount to each present `n` and converts counts to `10 log10 P(n)`."""
        var prev = -1.0
        var total = 0.0
        for n in range(self.n_count):
            var any_base = False
            for base in range(4):
                any_base = any_base or self.present[self._row(base, 0, FLANK_UNKNOWN, FLANK_UNKNOWN, n)]
            if any_base:
                prior[n] += 1.0
                if prev >= 0.0 and prior[n] > prev:
                    prior[n] = prev
                else:
                    prev = prior[n]
            total += prior[n]
        var log_prior = List[Float64](length=self.n_count, fill=-Float64.max)
        for n in range(self.n_count):
            if prior[n] > 0.0:
                log_prior[n] = 10.0 * log10(prior[n] / total)
        return log_prior^

    @staticmethod
    def _avg_db(a: Float64, b: Float64) -> Float64:
        if min(a, b) < -3000.0:
            var top = max(a, b)
            return top + 10.0 * log10(0.5 * (10.0 ** ((a - top) / 10.0) + 10.0 ** ((b - top) / 10.0)))
        return 10.0 * log10(0.5 * (10.0 ** (a / 10.0) + 10.0 ** (b / 10.0)))

    def _resolve(mut self):
        """Compacts `(base, left, right)` flanks into unique slots in `by_n` and `start`, records `covered`,
        and frees temporary `table` and `present` buffers."""
        comptime W = simd_width_of[DType.float64]()
        self.n_pad = (self.n_count + W - 1) // W * W
        self.covered = List[Bool](length=4 * self.n_count, fill=False)
        self.flank_slot = List[Int32](length=4 * _FLANKS * _FLANKS, fill=0)
        var slot_base = List[Int]()
        var slot_left = List[Int]()
        var slot_right = List[Int]()
        for base in range(4):
            for n in range(self.n_count):
                self.covered[base * self.n_count + n] = (
                    self.present[self._row(base, 0, FLANK_UNKNOWN, FLANK_UNKNOWN, n)]
                    and self.present[self._row(base, 1, FLANK_UNKNOWN, FLANK_UNKNOWN, n)]
                )
            var star_slot = len(slot_base)
            slot_base.append(base)
            slot_left.append(FLANK_UNKNOWN)
            slot_right.append(FLANK_UNKNOWN)
            for left in range(_FLANKS):
                for right in range(_FLANKS):
                    var key = (base * _FLANKS + left) * _FLANKS + right
                    if left == FLANK_UNKNOWN and right == FLANK_UNKNOWN:
                        self.flank_slot[key] = Int32(star_slot)
                        continue
                    var dedicated = False
                    for n in range(self.n_count):
                        if (
                            self.present[self._row(base, 0, left, right, n)]
                            or self.present[self._row(base, 1, left, right, n)]
                        ):
                            dedicated = True
                            break
                    if dedicated:
                        var s = len(slot_base)
                        self.flank_slot[key] = Int32(s)
                        slot_base.append(base)
                        slot_left.append(left)
                        slot_right.append(right)
                    else:
                        self.flank_slot[key] = Int32(star_slot)
        self.num_slots = len(slot_base)
        self.by_n = List[Float64](length=self.num_slots * _BY_N_STRANDS * self.m_count * self.n_pad, fill=0.0)
        self.start = List[Float64](length=self.num_slots * self.n_pad, fill=-Float64.max)
        for s in range(self.num_slots):
            var base = slot_base[s]
            var left = slot_left[s]
            var right = slot_right[s]
            for n in range(self.n_count):
                var at0 = self._offset(base, 0, left, right, n)
                var at1 = self._offset(base, 1, left, right, n)
                if self.log_prior[n] != -Float64.max and at0 >= 0 and at1 >= 0:
                    self.start[s * self.n_pad + n] = self.log_prior[n]
                for strand in range(2):
                    var at = at0 if strand == 0 else at1
                    if at < 0:
                        continue
                    for m in range(self.m_count):
                        self.by_n[self._by_n_slot(s, strand, m) + n] = self.table[at + m]
                if at0 >= 0 and at1 >= 0:
                    for m in range(self.m_count):
                        self.by_n[self._by_n_slot(s, STRAND_UNKNOWN, m) + n] = Self._avg_db(
                            self.table[at0 + m], self.table[at1 + m]
                        )
        # Drop dense parse-time buffers now that compact `by_n` / `start` / `covered` hold everything.
        self.table = List[Float64]()
        self.present = List[Bool]()

    @inline(.always)
    def _slot(self, base: Int, left: Int, right: Int) -> Int:
        return Int(self.flank_slot[(base * _FLANKS + left) * _FLANKS + right])

    @inline(.always)
    def _by_n_slot(self, slot: Int, strand: Int, m: Int) -> Int:
        return ((slot * _BY_N_STRANDS + strand) * self.m_count + m) * self.n_pad

    def _by_n(self, base: Int, strand: Int, left: Int, right: Int, m: Int) -> Int:
        return self._by_n_slot(self._slot(base, left, right), strand, m)

    def loaded(self) -> Bool:
        return self.n_count > 0

    def _row(self, base: Int, strand: Int, left: Int, right: Int, n: Int) -> Int:
        return (((base * _STRANDS + strand) * _FLANKS + left) * _FLANKS + right) * self.n_count + n

    def _at(self, base: Int, strand: Int, left: Int, right: Int, n: Int) -> Int:
        return self._row(base, strand, left, right, n) * self.m_count

    def _offset(self, base: Int, strand: Int, left: Int, right: Int, n: Int) -> Int:
        """Where the row for these flanks starts in `table`, else the `*` row's; -1 when n is not in the model."""
        var row = self._row(base, strand, left, right, n)
        if self.present[row]:
            return row * self.m_count
        row = self._row(base, strand, FLANK_UNKNOWN, FLANK_UNKNOWN, n)
        return row * self.m_count if self.present[row] else -1

    def covers(self, base: Int, n: Int) -> Bool:
        """Whether runs of `base` n long are in the model (both strands' `*` rows)."""
        if base < 0 or base > 3 or n < 0 or n >= self.n_count:
            return False
        return self.covered[base * self.n_count + n]

    def log_probability(self, base: Int, left: Int, right: Int, n: Int, m: Int, strand: Int) -> Float64:
        """10 log10 P(m | n): a read on `strand` (0, 1 or `STRAND_UNKNOWN`, the two strands' probabilities
        half each) reporting a run of `base` between `left` and `right` m long where it is n long (the flanks' row,
        else the `*` row); -Float64.max when n is not in the model."""
        if (
            base < 0
            or base > 3
            or left < 0
            or left >= _FLANKS
            or right < 0
            or right >= _FLANKS
            or n < 0
            or n >= self.n_count
        ):
            return -Float64.max
        var slot = self._slot(base, left, right)
        if self.start[slot * self.n_pad + n] == -Float64.max:
            return -Float64.max
        var k = min(max(m, 0), self.m_count - 1)
        var s = strand if (strand == 0 or strand == 1) else STRAND_UNKNOWN
        return self.by_n[self._by_n_slot(slot, s, k) + n]

    def most_likely(self, base: Int, left: Int, right: Int, lengths: List[Int], strands: List[Int]) -> Int:
        """The run length n most likely given the reads' lengths `lengths` (each on `strands`' strand: 0, 1 or
        `STRAND_UNKNOWN`), `base` between `left` and `right` (0..3, or `FLANK_UNKNOWN`): the n that maximizes
        log P(n) plus the sum of log P(m | n, ...), the shorter on ties; -1 when no n is in the model."""
        var scores = List[Float64]()
        var cnt = List[Int]()
        return self.most_likely_with_scratch(base, left, right, lengths, strands, scores, cnt)

    def most_likely_with_scratch(
        self,
        base: Int,
        left: Int,
        right: Int,
        lengths: List[Int],
        strands: List[Int],
        mut scores: List[Float64],
        mut cnt: List[Int],
    ) -> Int:
        """As `most_likely`, reusing caller-supplied `scores` and `cnt` scratch buffers."""
        if self.n_count == 0 or base < 0 or base > 3 or left < 0 or left >= _FLANKS or right < 0 or right >= _FLANKS:
            return -1
        comptime W = simd_width_of[DType.float64]()
        var slot = self._slot(base, left, right)
        var first = slot * self.n_pad
        cnt.resize(self.n_count, 0)
        for n in range(self.n_count):
            cnt[n] = 0
        var n_obs = 0
        var min_m = self.n_count
        var max_m = -1
        var any_overflow = False
        var len_p = lengths.unsafe_ptr()
        var n_len = len(lengths)
        for k in range(n_len):
            var len_k = len_p[unsafe_offset=k]
            if len_k < 0:
                continue
            n_obs += 1
            if len_k < self.n_count:
                cnt[len_k] += 1
                if len_k < min_m:
                    min_m = len_k
                if len_k > max_m:
                    max_m = len_k
            else:
                any_overflow = True

        # Compute [lo_n, hi_n] BEFORE accumulating `by_n` so we accumulate only 1-2 ZMM registers in the common case.
        var lo_n = 0
        var hi_n = self.n_count - 1
        if n_obs > 0:
            var p10 = 0
            var p90 = 0
            if not any_overflow:
                var target_lo = n_obs // 10
                var target_hi = n_obs - 1 - n_obs // 10
                var seen = 0
                var got_lo = False
                for n in range(min_m, max_m + 1):
                    seen += cnt[n]
                    if not got_lo and seen > target_lo:
                        p10 = n
                        got_lo = True
                    if seen > target_hi:
                        p90 = n
                        break
            else:
                var obs = List[Int](capacity=n_obs)
                for k in range(n_len):
                    if len_p[unsafe_offset=k] >= 0:
                        obs.append(len_p[unsafe_offset=k])
                sort(obs)
                p10 = obs[n_obs // 10]
                p90 = obs[n_obs - 1 - n_obs // 10]
            var margin = max(2, min(4, p90 // 8))
            var cand_lo = max(0, p10 - margin)
            var cand_hi = min(self.n_count - 1, p90 + margin)
            var any_in_window = False
            for n in range(cand_lo, cand_hi + 1):
                if self.start[first + n] != -Float64.max:
                    any_in_window = True
                    break
            if any_in_window:
                lo_n = cand_lo
                hi_n = cand_hi

        scores.resize(unsafe_uninit_length=self.n_pad)
        var out = scores.unsafe_ptr()
        var rows = self.by_n.unsafe_ptr()
        var start_p = self.start.unsafe_ptr().unsafe_offset(first)
        var win_lo = (lo_n // W) * W
        var win_hi = min(self.n_pad, ((hi_n + W) // W) * W)
        var has_strands = len(strands) > 0
        if win_hi - win_lo == W:
            var acc = start_p.unsafe_load[width=W](win_lo)
            for k in range(n_len):
                var len_k = len_p[unsafe_offset=k]
                if len_k < 0:
                    continue
                var raw_s = strands[k] if has_strands and k < len(strands) else STRAND_UNKNOWN
                var st = raw_s if (raw_s == 0 or raw_s == 1) else STRAND_UNKNOWN
                var row = rows.unsafe_offset(self._by_n_slot(slot, st, min(len_k, self.m_count - 1)) + win_lo)
                acc = acc + row.unsafe_load[width=W](0)
            out.unsafe_store(win_lo, acc)
        elif win_hi - win_lo == 2 * W:
            var acc0 = start_p.unsafe_load[width=W](win_lo)
            var acc1 = start_p.unsafe_load[width=W](win_lo + W)
            for k in range(n_len):
                var len_k = len_p[unsafe_offset=k]
                if len_k < 0:
                    continue
                var raw_s = strands[k] if has_strands and k < len(strands) else STRAND_UNKNOWN
                var st = raw_s if (raw_s == 0 or raw_s == 1) else STRAND_UNKNOWN
                var row = rows.unsafe_offset(self._by_n_slot(slot, st, min(len_k, self.m_count - 1)) + win_lo)
                acc0 = acc0 + row.unsafe_load[width=W](0)
                acc1 = acc1 + row.unsafe_load[width=W](W)
            out.unsafe_store(win_lo, acc0)
            out.unsafe_store(win_lo + W, acc1)
        else:
            var n = win_lo
            while n < win_hi:
                out.unsafe_store(n, start_p.unsafe_load[width=W](n))
                n += W
            for k in range(n_len):
                var len_k = len_p[unsafe_offset=k]
                if len_k < 0:
                    continue
                var raw_s = strands[k] if has_strands and k < len(strands) else STRAND_UNKNOWN
                var st = raw_s if (raw_s == 0 or raw_s == 1) else STRAND_UNKNOWN
                var row = rows.unsafe_offset(self._by_n_slot(slot, st, min(len_k, self.m_count - 1)))
                n = win_lo
                while n < win_hi:
                    out.unsafe_store(n, out.unsafe_load[width=W](n) + row.unsafe_load[width=W](n))
                    n += W

        var best_n = -1
        var best_value = -Float64.max
        for n in range(lo_n, hi_n + 1):
            if start_p[unsafe_offset=n] == -Float64.max:
                continue
            var sv = out[unsafe_offset=n]
            if sv > best_value:
                best_n = n
                best_value = sv
        if best_n >= 0 and n_len >= 3 and max_m >= min_m:
            var max_cnt = 0
            for n in range(min_m, max_m + 1):
                if cnt[n] > max_cnt:
                    max_cnt = cnt[n]
            var left_peak = 0
            var lp_hi = min(best_n, max_m + 1)
            for n in range(min_m, lp_hi):
                if cnt[n] > left_peak:
                    left_peak = cnt[n]
            var right_peak = 0
            var rp_lo = max(best_n + 1, min_m)
            for n in range(rp_lo, max_m + 1):
                if cnt[n] > right_peak:
                    right_peak = cnt[n]
            var c_best = cnt[best_n]
            var sharp_peak = False
            if best_n > 0 and best_n + 1 < self.m_count:
                var p0 = self.by_n[self._by_n_slot(slot, STRAND_UNKNOWN, best_n) + best_n]
                var pl = self.by_n[self._by_n_slot(slot, STRAND_UNKNOWN, best_n - 1) + best_n]
                var pr = self.by_n[self._by_n_slot(slot, STRAND_UNKNOWN, best_n + 1) + best_n]
                sharp_peak = (p0 - pl >= 6.0) and (p0 - pr >= 6.0)
            var zero_valley = c_best == 0 and left_peak >= 2 and right_peak >= 2
            var dip_valley = (
                sharp_peak
                and c_best > 0
                and best_n > 0
                and best_n + 1 < self.n_count
                and c_best < cnt[best_n - 1]
                and c_best < cnt[best_n + 1]
                and c_best * 3 <= max_cnt
            )
            if max_cnt >= 3 and (zero_valley or dip_valley):
                var alt_n = -1
                var alt_value = -Float64.max
                for n in range(lo_n, hi_n + 1):
                    if start_p[unsafe_offset=n] == -Float64.max:
                        continue
                    if cnt[n] * 2 >= max_cnt and cnt[n] >= 2 and out[unsafe_offset=n] > alt_value:
                        alt_n = n
                        alt_value = out[unsafe_offset=n]
                if alt_n >= 0:
                    return alt_n
        return best_n
