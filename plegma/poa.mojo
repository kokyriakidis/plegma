"""Partial order alignment of a set of reads, as `plegma poa` runs it, reads anchored at both ends or at one.

Core types and options live in `poa_types.mojo`; snapshot mini-batch parallel alignment and sequential/batched
graph fusion live in `poa_batch.mojo`; one-sided and two-side backbone assembly live in `poa_sides.mojo`;
anchored-read quality checks and reach/trimming live in `anchored.mojo`; two-side joining lives in `join.mojo`.
"""

from karan import Aligner

from .anchored import (
    FOREIGN_SPANNING,
    _STRAY,
    as_built,
    _ends_checked_pooled,
    _find_foreign_pooled,
    without_reads,
)
from .graph import Graph
from .kernel import BOTH, LEFT, PREFIX, RIGHT, SUFFIX
from .poa_batch import _add_anchored, _add_spanning, _add_strays
from .poa_sides import _without_spanning
from .poa_types import (
    ANCHOR_SPREAD,
    BAND_MAX,
    INPUT_ORDER,
    GUIDE_ORDER,
    LONGEST_FIRST,
    Poa,
    PoaOptions,
    PoaScratch,
    _letters,
    _listed,
    _longest_first,
    _ordered,
)
from .trace import POA, Trace


def _with_spanning(
    var graph: Graph,
    mut names: List[String],
    mut seqs: List[List[UInt8]],
    var spanning: List[Int],
    left: List[Int],
    right: List[Int],
    var strays: List[Int],
    anchor_of: List[Int],
    options: PoaOptions,
    mut aligner: PoaScratch,
    mut karan_aligner: Aligner,
    trace: Trace,
) raises -> Poa:
    """The POA of reads some of which span both anchors (or of a starting `graph`): the spanning reads in order, the
    one-sided reads that are not another copy's, the consensus taken, then the rest (which do not vote)."""
    var starting = len(graph.paths)
    var shown = List[Int]()
    for p in range(starting):
        shown.append(p)
    var path_of = List[Int](length=len(seqs), fill=-1)
    var reversed = _add_spanning(
        graph, names, seqs, _ordered(seqs, spanning, options.order, options.threads), options, path_of, aligner
    )
    var members = List[Int]()
    for p in range(starting):
        members.append(p)
    for r in spanning:
        members.append(path_of[r])
    var foreign = List[Int]()
    if len(spanning) >= FOREIGN_SPANNING and len(left) + len(right) > 0:
        var core = _letters(graph, graph.heaviest_path_spanning(aligner.order_of(graph), members))
        foreign = _find_foreign_pooled(
            karan_aligner, aligner.worker_aligners, core, seqs, spanning, left, right, options.threads
        )
        if trace.on(POA) and len(foreign) > 0:
            trace.line(POA, t"another copy's (no vote): reads {_listed(foreign)}")
    var kept_left = without_reads(left, foreign)
    var kept_right = without_reads(right, foreign)
    _add_anchored(graph, names, seqs, _longest_first(seqs, kept_left), options, PREFIX, path_of, aligner, members)
    _add_anchored(graph, names, seqs, _longest_first(seqs, kept_right), options, SUFFIX, path_of, aligner, members)
    var consensus = List[List[UInt8]]()
    if len(left) + len(right) > 0:
        consensus.append(_letters(graph, graph.heaviest_path_spanning(aligner.order_of(graph), members)))
    _add_anchored(
        graph,
        names,
        seqs,
        _longest_first(seqs, without_reads(left, kept_left)),
        options,
        PREFIX,
        path_of,
        aligner,
        members,
    )
    _add_anchored(
        graph,
        names,
        seqs,
        _longest_first(seqs, without_reads(right, kept_right)),
        options,
        SUFFIX,
        path_of,
        aligner,
        members,
    )
    _add_strays(graph, names, seqs, strays, options, path_of, aligner)
    for r in range(len(seqs)):
        shown.append(path_of[r])
    var out = Poa(graph^, shown^, spanning^)
    out.consensus = consensus^
    foreign.extend(strays.copy())
    sort(foreign)
    out.foreign = foreign^
    out.anchors = as_built(anchor_of)
    sort(reversed)
    if trace.on(POA) and len(reversed) > 0:
        trace.line(POA, t"reverse-complemented: reads {_listed(reversed)}")
    out.reversed = reversed^
    return out^


def poa(
    mut names: List[String],
    mut seqs: List[List[UInt8]],
    anchors: List[Int],
    options: PoaOptions,
    var start: Graph,
) raises -> Poa:
    """The POA of `seqs` (`names` theirs), each anchored as `anchors` says (`BOTH`, `LEFT` or `RIGHT`), into
    `start` (a graph made from an existing MSA, or empty)."""
    var aligner = PoaScratch()
    var karan_aligner = Aligner(warm=False)
    return poa_with_scratch(names, seqs, anchors, options, start^, aligner, karan_aligner)


def poa_with_scratch(
    mut names: List[String],
    mut seqs: List[List[UInt8]],
    anchors: List[Int],
    options: PoaOptions,
    var start: Graph,
    mut aligner: PoaScratch,
    mut karan_aligner: Aligner,
) raises -> Poa:
    """As `poa`, reusing `aligner` and `karan_aligner` across calls."""
    if len(names) != len(seqs):
        raise Error(t"poa: {len(names)} names for {len(seqs)} sequences")
    return _poa_with_scratch(names, seqs, anchors, options, start^, aligner, karan_aligner)


def _poa_with_scratch(
    mut names: List[String],
    mut seqs: List[List[UInt8]],
    anchors: List[Int],
    options: PoaOptions,
    var start: Graph,
    mut aligner: PoaScratch,
    mut karan_aligner: Aligner,
) raises -> Poa:
    """Internal `poa_with_scratch` that also accepts an empty `names` list to skip synthetic name allocations."""
    options.check()
    if len(names) != 0 and len(names) != len(seqs):
        raise Error(t"poa: {len(names)} names for {len(seqs)} sequences")
    if len(anchors) != len(seqs):
        raise Error(t"poa: {len(anchors)} anchors for {len(seqs)} sequences")
    for anchor in anchors:
        if anchor != BOTH and anchor != LEFT and anchor != RIGHT:
            raise Error(
                t"poa: a read anchored {anchor}: only BOTH, LEFT or RIGHT reads build a POA (consensus leaves INSIDE"
                t" reads out)"
            )
    if len(start.paths) > 0 and len(start) == 0:
        raise Error(t"poa: the starting MSA's {len(start.paths)} rows hold no letter")
    if len(seqs) == 0 and len(start.paths) == 0:
        return Poa(start^, List[Int](), List[Int]())
    var anchor_of = _ends_checked_pooled(karan_aligner, aligner.worker_aligners, seqs, anchors, options.threads)
    var spanning = List[Int]()
    var left = List[Int]()
    var right = List[Int]()
    var strays = List[Int]()
    for r in range(len(seqs)):
        if anchor_of[r] == LEFT:
            left.append(r)
        elif anchor_of[r] == RIGHT:
            right.append(r)
        elif anchor_of[r] == _STRAY:
            strays.append(r)
        else:
            spanning.append(r)
    var trace = Trace()
    if trace.on(POA):
        for r in range(len(seqs)):
            if anchor_of[r] != anchors[r]:
                var now = "left" if anchor_of[r] == LEFT else ("right" if anchor_of[r] == RIGHT else "neither")
                trace.line(POA, t"read {r} given as spanning: its ends agree with the {now} reads'")
        var order_name = "guide" if options.order == GUIDE_ORDER else (
            "longest first" if options.order == LONGEST_FIRST else "input"
        )
        trace.line(
            POA,
            String(
                len(seqs),
                " reads: ",
                len(spanning),
                " spanning, ",
                len(left),
                " left, ",
                len(right),
                " right; ",
                len(start.paths),
                " starting rows; ",
                order_name,
                " order, ",
                "pinned" if options.seeded else "unpinned",
            ),
        )
    if len(spanning) > 0 or len(start.paths) > 0:
        return _with_spanning(
            start^, names, seqs, spanning^, left, right, strays^, anchor_of, options, aligner, karan_aligner, trace
        )
    return _without_spanning(
        start^, names, seqs, spanning^, left, right, strays^, anchor_of, options, aligner, karan_aligner, trace
    )
