"""Tracing: the decisions plegma takes, on stderr, for whoever needs to see why a consensus or an MSA came out as it
did.

`PLEGMA_TRACE` names the topics, comma-separated, or `all`:

- `poa`: the reads by anchor and their order, a read reverse-complemented (`-s`), a one-sided read found to be another
  copy's, the two sides of an assembly with no spanning read and how (and where) they were joined, a one-sided
  consensus cut.
- `pins`: the pins each pinned alignment keeps (chain length, pins, windows).
- `polish`: every round's edits and cost, the reads left out as outliers, the run lengths a homopolymer model changed.
- `clustered`: the clusters `clustered_consensus` starts from, each merge and why, the reads moved per refinement.
- `phased`: the places the two haplotypes differ and where each unlabelled read went.
- `reference`: per sequence of `on_reference`, how it was paired with the reference, and the fallback.

Each line is written whole (`plegma[topic] ...`), so lines from threads (`plegma ref -t`, a caller's threads) do not
interleave within a line. The variable is read where a `Trace()` is made (each call, and per read in pinned alignment);
tracing stays out of inner loops: off, it costs one branch per traced decision.
"""

from std.os import getenv
from std.sys import stderr

comptime POA = 1
comptime PINS = 2
comptime POLISH = 4
comptime CLUSTERED = 8
comptime PHASED = 16
comptime REFERENCE = 32
comptime _ALL = 63


def _name(topic: Int) -> StaticString:
    match topic:
        case == POA:
            return "poa"
        case == PINS:
            return "pins"
        case == POLISH:
            return "polish"
        case == CLUSTERED:
            return "clustered"
        case == PHASED:
            return "phased"
        case _:
            return "reference"


struct Trace(ImplicitlyCopyable):
    """The topics `PLEGMA_TRACE` turns on, read when made."""

    var topics: Int

    def __init__(out self):
        self.topics = 0
        var wanted = getenv("PLEGMA_TRACE")
        if wanted.byte_length() == 0:
            return
        for word in wanted.split(","):
            var name = word.strip()
            if name == "all" or name == "1":  # `1`: everything, as `all`
                self.topics = _ALL
                return
            for topic in [POA, PINS, POLISH, CLUSTERED, PHASED, REFERENCE]:
                if name == _name(topic):
                    self.topics |= topic
                    break

    @inline(.always)
    def on(self, topic: Int) -> Bool:
        return self.topics & topic != 0

    def line[W: Writable](self, topic: Int, message: W):
        """`message` as one line under `topic`, when it is on (a t-string is formatted only then)."""
        if self.on(topic):
            print(
                String(t"plegma[{_name(topic)}] {message}\n"), end="", file=stderr
            )  # one write: lines never interleave
