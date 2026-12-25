"""Several consensus sequences: the sequences clustered by the MSA columns where they disagree (abPOA's -d).

A column is heterozygous when its second most common letter (a gap counting as one) is carried by at least
`min_freq` of the sequences. Over those columns the sequences are clustered by k-modes (Hamming distance, a column of
two letters counting `SUBSTITUTION_WEIGHT` columns where a gap is one of the two; each cluster's mode its commonest
letter per column), seeded with the sequence nearest all others and then each time the
one furthest from the seeds so far, its distance weighted by how many sequences share its letters there (a lone
read's error is never a seed over an allele many carry); a cluster left smaller than `min_freq` of the sequences
joins its nearest large neighbour. A row's `MISSING` letters, where it has no letter to give (a read anchored at one
end, past its far end), count for no column and set it apart from none.
"""


from std.atomic import Atomic

from karan.common import spread, thread_count

from .graph import Graph
from .kernel import LEFT, RIGHT


comptime MAX_ROUNDS = 50
"""k-modes rounds at most (they stop when no row moves)."""

comptime GAP = UInt8(ord("-"))

comptime MISSING = UInt8(ord("."))
"""A row's letter where it covers no column (`cluster_rows`)."""

comptime SUBSTITUTION_WEIGHT = 3
"""A column where the rows disagree by two letters counts this many times one where some rows have a gap: HiFi reads
slip in runs (a gap) far more often than they misread a letter, so the letters apart are the likelier alleles."""


def _hamming(a: List[UInt8], b: List[UInt8], weights: List[Int]) -> Int:
    var d = 0
    for c in range(len(a)):
        if a[c] != b[c] and a[c] != MISSING and b[c] != MISSING:
            d += weights[c]
    return d


def _commonest(letters: List[List[UInt8]], label: List[Int], k: Int, mode: List[UInt8]) -> List[UInt8]:
    """Per column the commonest letter of the rows labelled `k` (the mode's own on a tie; `mode` with no rows)."""
    var out = mode.copy()
    var counts = List[Int](length=256, fill=0)
    var touched = List[Int](capacity=8)
    for c in range(len(mode)):
        touched.clear()
        for i in range(len(letters)):
            if label[i] == k:
                var b = Int(letters[i][c])
                if b == Int(MISSING):
                    continue
                if counts[b] == 0:
                    touched.append(b)
                counts[b] += 1
        # Keep ascending byte order on ties (identical to scanning `b in range(256)`).
        for a in range(1, len(touched)):
            var key = touched[a]
            var j = a
            while j > 0 and touched[j - 1] > key:
                touched[j] = touched[j - 1]
                j -= 1
            touched[j] = key
        var best = Int(mode[c])
        for b in touched:
            if counts[b] > counts[best]:
                best = b
        for b in touched:
            counts[b] = 0
        out[c] = UInt8(best)
    return out^


def _het_columns(rows: List[String], floor: Int, mut weights: List[Int]) -> List[Int]:
    """The columns whose second commonest letter at least `floor` rows hold (`MISSING` aside), and in `weights` what
    a difference in each costs: `SUBSTITUTION_WEIGHT` between two letters, 1 against a gap."""
    var width = rows[0].byte_length()
    var columns = List[Int]()
    var counts = List[Int](length=256, fill=0)
    var touched = List[Int](capacity=8)
    for c in range(width):
        touched.clear()
        for r in rows:
            var b = Int(r.as_bytes()[c])
            if b == Int(MISSING):
                continue
            if counts[b] == 0:
                touched.append(b)
            counts[b] += 1
        if len(touched) >= 2:
            for a in range(1, len(touched)):
                var key = touched[a]
                var j = a
                while j > 0 and touched[j - 1] > key:
                    touched[j] = touched[j - 1]
                    j -= 1
                touched[j] = key
            var first = 0
            var second = 0
            var first_letter = 0
            var second_letter = 0
            for b in touched:
                if counts[b] > first:
                    second = first
                    second_letter = first_letter
                    first = counts[b]
                    first_letter = b
                elif counts[b] > second:
                    second = counts[b]
                    second_letter = b
            if second >= floor:
                columns.append(c)
                var substitution = UInt8(first_letter) != GAP and UInt8(second_letter) != GAP
                weights.append(SUBSTITUTION_WEIGHT if substitution else 1)
        for b in touched:
            counts[b] = 0
    return columns^


def _whole(letters: List[List[UInt8]]) -> List[Bool]:
    """The rows that may start a mode: those with the fewest `MISSING` letters. A row with more is nearer every other
    for what it lacks (one lacking every column is at distance 0 from all: as the first mode it left no second,
    and one short read undid a split)."""
    var lacking = List[Int](capacity=len(letters))
    var least = Int.max
    for row in letters:
        var count = 0
        for letter in row:
            count += Int(letter == MISSING)
        lacking.append(count)
        least = min(least, count)
    var whole = List[Bool](capacity=len(letters))
    for count in lacking:
        whole.append(count == least)
    return whole^


def _first_mode(
    letters: List[List[UInt8]], weights: List[Int], whole: List[Bool], threads: Int, mut sharing: List[Int]
) -> Int:
    """Of the `whole` rows the one nearest every other (least summed distance, the first of equals), and in `sharing`
    how many rows hold each row's letters."""
    var n = len(letters)
    var totals = List[Int](length=n, fill=0)
    for i in range(n):
        sharing[i] = 1
    var workers = thread_count(threads, n)
    if workers > 1 and n >= 32 and len(weights) >= 4:
        var w_totals = List[Int](length=workers * n, fill=0)
        var w_sharing = List[Int](length=workers * n, fill=0)
        var wt_p = w_totals.unsafe_ptr()
        var ws_p = w_sharing.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def row_distances(slot: Int) {mut taken, imm n, imm letters, imm weights, imm wt_p, imm ws_p}:
            var base = slot * n
            while True:
                var i = Int(taken.fetch_add(1))
                if i >= n:
                    return
                var row_total = 0
                var row_shared = 0
                ref li = letters[i]
                for j in range(i + 1, n):
                    var d = _hamming(li, letters[j], weights)
                    row_total += d
                    wt_p[unsafe_offset=base + j] += d
                    if d == 0:
                        row_shared += 1
                        ws_p[unsafe_offset=base + j] += 1
                wt_p[unsafe_offset=base + i] += row_total
                ws_p[unsafe_offset=base + i] += row_shared

        spread(row_distances, workers, workers)
        for slot in range(workers):
            var base = slot * n
            for i in range(n):
                totals[i] += w_totals[base + i]
                sharing[i] += w_sharing[base + i]
    else:
        for i in range(n):
            ref li = letters[i]
            var row_total = 0
            var row_shared = 0
            for j in range(i + 1, n):
                var d = _hamming(li, letters[j], weights)
                row_total += d
                totals[j] += d
                if d == 0:
                    row_shared += 1
                    sharing[j] += 1
            totals[i] += row_total
            sharing[i] += row_shared
    var first_mode = 0
    var least = Int.max
    for i in range(n):
        if whole[i] and totals[i] < least:
            least = totals[i]
            first_mode = i
    return first_mode


def _modes(
    letters: List[List[UInt8]],
    weights: List[Int],
    whole: List[Bool],
    sharing: List[Int],
    first_mode: Int,
    max_clusters: Int,
) -> List[List[UInt8]]:
    """At most `max_clusters` starting modes: row `first_mode`'s letters, then each time the `whole` row furthest
    from the modes so far times the rows sharing its letters, until none is apart."""
    var n = len(letters)
    var modes = List[List[UInt8]]()
    modes.append(letters[first_mode].copy())
    var min_dist = List[Int](capacity=n)
    for i in range(n):
        min_dist.append(_hamming(letters[i], modes[0], weights))
    while len(modes) < max_clusters:
        var furthest = -1
        var far = 0
        for i in range(n):
            if whole[i] and min_dist[i] * sharing[i] > far:
                far = min_dist[i] * sharing[i]
                furthest = i
        if furthest < 0:
            break
        modes.append(letters[furthest].copy())
        if len(modes) < max_clusters:
            ref added = modes[len(modes) - 1]
            for i in range(n):
                min_dist[i] = min(min_dist[i], _hamming(letters[i], added, weights))
    return modes^


def _k_modes(letters: List[List[UInt8]], weights: List[Int], mut modes: List[List[UInt8]]) -> List[Int]:
    """Each row's mode after k-modes: every row joins its nearest mode (the first of equals) and each mode becomes
    its rows' commonest letter per column, until no row moves (at most `MAX_ROUNDS`)."""
    var n = len(letters)
    var label = List[Int](length=n, fill=-1)
    for _ in range(MAX_ROUNDS):
        var moved = False
        for i in range(n):
            var best = 0
            var best_d = Int.max
            for k in range(len(modes)):
                var d = _hamming(letters[i], modes[k], weights)
                if d < best_d:
                    best_d = d
                    best = k
            if best != label[i]:
                moved = True
                label[i] = best
        if not moved:
            break
        for k in range(len(modes)):
            modes[k] = _commonest(letters, label, k, modes[k])
    return label^


def _cluster_letters(
    letters: List[List[UInt8]],
    weights: List[Int],
    n: Int,
    floor: Int,
    max_clusters: Int,
    threads: Int,
) -> List[List[Int]]:
    var everyone = List[Int](capacity=n)
    for i in range(n):
        everyone.append(i)
    var out = List[List[Int]]()
    var sharing = List[Int](length=n, fill=0)
    var whole = _whole(letters)
    var first = _first_mode(letters, weights, whole, threads, sharing)
    var modes = _modes(letters, weights, whole, sharing, first, max_clusters)
    if len(modes) < 2:
        out.append(everyone^)
        return out^
    var label = _k_modes(letters, weights, modes)
    # Clusters under the floor join the nearest large cluster's mode.
    var size = List[Int](length=len(modes), fill=0)
    for i in range(n):
        size[label[i]] += 1
    var large = 0
    for k in range(len(modes)):
        if size[k] >= floor:
            large += 1
    if large < 2:
        out.append(everyone^)
        return out^
    for i in range(n):
        if size[label[i]] >= floor:
            continue
        var best = label[i]
        var best_d = Int.max
        for k in range(len(modes)):
            if size[k] >= floor:
                var d = _hamming(letters[i], modes[k], weights)
                if d < best_d:
                    best_d = d
                    best = k
        label[i] = best
    for k in range(len(modes)):
        var members = List[Int]()
        for i in range(n):
            if label[i] == k:
                members.append(i)
        if len(members) > 0:
            out.append(members^)
    # In order of their first rows, as abPOA lists them.
    for a in range(1, len(out)):
        var at = a
        while at > 0 and out[at - 1][0] > out[at][0]:
            out.swap_elements(at - 1, at)
            at -= 1
    return out^


def cluster_rows(rows: List[String], max_clusters: Int, min_freq: Float64, threads: Int = 1) raises -> List[List[Int]]:
    """The rows' clusters, at most `max_clusters`, each as row indices, in order of their first rows."""
    var n = len(rows)
    var everyone = List[Int](capacity=n)
    for i in range(n):
        everyone.append(i)
    var out = List[List[Int]]()
    if n == 0 or max_clusters < 2:
        out.append(everyone^)
        return out^
    var width = rows[0].byte_length()
    for r in range(n):
        if rows[r].byte_length() != width:
            raise Error(t"cluster_rows: row {r} has {rows[r].byte_length()} columns, row 0 {width}: not one MSA")
    var floor = max(1, Int(min_freq * Float64(n) + 0.999999))
    var weights = List[Int]()
    var columns = _het_columns(rows, floor, weights)
    if len(columns) == 0:
        out.append(everyone^)
        return out^
    var letters = List[List[UInt8]](capacity=n)
    for i in range(n):
        var key = List[UInt8](capacity=len(columns))
        for c in columns:
            key.append(rows[i].as_bytes()[c])
        letters.append(key^)
    return _cluster_letters(letters, weights, n, floor, max_clusters, threads)


def cluster_graph(
    graph: Graph,
    shown: List[Int],
    anchor: Int,
    max_clusters: Int,
    min_freq: Float64,
    threads: Int = 1,
) raises -> List[List[Int]]:
    """Direct-from-graph equivalent of `Graph.msa()` (+ trailing/leading `MISSING` for `LEFT`/`RIGHT`) followed by
    `cluster_rows`, avoiding allocating the dense `n * width` ASCII MSA matrix."""
    var n = len(shown)
    var everyone = List[Int](capacity=n)
    for i in range(n):
        everyone.append(i)
    var out = List[List[Int]]()
    if n == 0 or max_clusters < 2:
        out.append(everyone^)
        return out^
    var width = graph.column_count()
    if width == 0:
        out.append(everyone^)
        return out^
    var place = graph.column_order()
    var floor = max(1, Int(min_freq * Float64(n) + 0.999999))
    var node_count = List[Int32](length=len(graph), fill=0)
    var start_c = List[Int](length=n, fill=0)
    var end_c = List[Int](length=n, fill=width - 1)
    var diff = List[Int32](length=width + 1, fill=0)
    for k in range(n):
        ref path = graph.paths[shown[k]]
        var min_pos = width
        var max_pos = -1
        for node_i in path:
            var node = Int(node_i)
            node_count[node] += 1
            if anchor == LEFT or anchor == RIGHT:
                var pos = place[Int(graph.columns[node])]
                if pos < min_pos:
                    min_pos = pos
                if pos > max_pos:
                    max_pos = pos
        if anchor == LEFT:
            if max_pos < 0:
                start_c[k] = width
                end_c[k] = -1
            else:
                start_c[k] = 0
                end_c[k] = max_pos
                diff[0] += 1
                diff[max_pos + 1] -= 1
        elif anchor == RIGHT:
            if max_pos < 0:
                start_c[k] = width
                end_c[k] = -1
            else:
                start_c[k] = min_pos
                end_c[k] = width - 1
                diff[min_pos] += 1
                diff[width] -= 1
        else:
            diff[0] += 1
            diff[width] -= 1
    var col_at_place = List[Int32](length=width, fill=-1)
    for col in range(width):
        col_at_place[place[col]] = Int32(col)
    var counts = List[Int](length=256, fill=0)
    var touched = List[Int](capacity=8)
    var weights = List[Int]()
    var het_pos = List[Int]()
    var het_idx_of_col = List[Int32](length=width, fill=-1)
    var non_missing = 0
    for c in range(width):
        non_missing += Int(diff[c])
        if non_missing <= 0:
            continue
        touched.clear()
        var total_letters = 0
        var col = Int(col_at_place[c])
        var m = Int(graph.column_first[col])
        while m >= 0:
            var cnt = Int(node_count[m])
            if cnt > 0:
                var b = Int(graph.bases[m])
                if counts[b] == 0:
                    touched.append(b)
                counts[b] += cnt
                total_letters += cnt
            m = Int(graph.column_next[m])
        var gap_count = non_missing - total_letters
        if gap_count > 0:
            var gb = Int(GAP)
            if counts[gb] == 0:
                touched.append(gb)
            counts[gb] += gap_count
        if len(touched) >= 2:
            for a in range(1, len(touched)):
                var key = touched[a]
                var j = a
                while j > 0 and touched[j - 1] > key:
                    touched[j] = touched[j - 1]
                    j -= 1
                touched[j] = key
            var first = 0
            var second = 0
            var first_letter = 0
            var second_letter = 0
            for b in touched:
                if counts[b] > first:
                    second = first
                    second_letter = first_letter
                    first = counts[b]
                    first_letter = b
                elif counts[b] > second:
                    second = counts[b]
                    second_letter = b
            if second >= floor:
                het_idx_of_col[col] = Int32(len(weights))
                het_pos.append(c)
                var substitution = UInt8(first_letter) != GAP and UInt8(second_letter) != GAP
                weights.append(SUBSTITUTION_WEIGHT if substitution else 1)
        for b in touched:
            counts[b] = 0
    var n_het = len(weights)
    if n_het == 0:
        out.append(everyone^)
        return out^
    var letters = List[List[UInt8]](capacity=n)
    for k in range(n):
        var key = List[UInt8](length=n_het, fill=GAP)
        if anchor == LEFT or anchor == RIGHT:
            var sc = start_c[k]
            var ec = end_c[k]
            for hi in range(n_het):
                var pos = het_pos[hi]
                if pos < sc or pos > ec:
                    key[hi] = MISSING
        ref path = graph.paths[shown[k]]
        for node_i in path:
            var node = Int(node_i)
            var hi = Int(het_idx_of_col[Int(graph.columns[node])])
            if hi >= 0:
                key[hi] = graph.bases[node]
        letters.append(key^)
    return _cluster_letters(letters, weights, n, floor, max_clusters, threads)
