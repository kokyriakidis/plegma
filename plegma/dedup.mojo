"""Shared fast sequence hashing and intrusive-bucket exact-sequence deduplication."""

from std.collections import Dict


@inline(.always)
def seq_hash(seq: Span[UInt8, _], salt: Int = 0) -> UInt64:
    """Fast 64-bit hash over `seq` (and optional integer `salt`), processing 8 bytes per step."""
    var p = seq.unsafe_ptr()
    var n = len(seq)
    var h = UInt64(0x9E3779B97F4A7C15) ^ (UInt64(salt) * UInt64(0xBF58476D1CE4E5B9))
    h ^= UInt64(n) * UInt64(0x94D049BB133111EB)
    var i = 0
    while i + 8 <= n:
        var w = p.unsafe_offset(i).unsafe_bitcast[UInt64]().unsafe_load()
        h = (h ^ w) * UInt64(0x9E3779B97F4A7C15)
        h ^= h >> 29
        i += 8
    var tail = UInt64(0)
    var shift = UInt64(0)
    while i < n:
        tail |= UInt64(p[unsafe_offset=i]) << shift
        shift += 8
        i += 1
    if shift > 0:
        h = (h ^ tail) * UInt64(0x9E3779B97F4A7C15)
    h ^= h >> 32
    h *= UInt64(0xD6E8FEB86659FD93)
    h ^= h >> 32
    return h


struct SeqDedup(Movable):
    """Zero-copy exact-sequence deduplication table using intrusive collision chains (no overflow Dict)."""

    var buckets: Dict[UInt64, Int]
    var rep_id: List[Int]
    var rep_salt: List[Int]
    var next_in_bucket: List[Int]

    def __init__(out self):
        self.buckets = Dict[UInt64, Int]()
        self.rep_id = List[Int]()
        self.rep_salt = List[Int]()
        self.next_in_bucket = List[Int]()

    def find(self, h: UInt64, seq: List[UInt8], seqs: List[List[UInt8]], salt: Int = 0) -> Int:
        """Returns the representative sequence id matching `(seq, salt)`, or -1 if absent."""
        var slot = self.buckets.get(h, -1)
        while slot >= 0:
            if self.rep_salt[slot] == salt and seqs[self.rep_id[slot]] == seq:
                return self.rep_id[slot]
            slot = self.next_in_bucket[slot]
        return -1

    def find_slot(self, h: UInt64, seq: List[UInt8], seqs: List[List[UInt8]], salt: Int = 0) -> Int:
        """Returns the representative slot `0..len(rep_id)-1` matching `(seq, salt)`, or -1 if absent."""
        var slot = self.buckets.get(h, -1)
        while slot >= 0:
            if self.rep_salt[slot] == salt and seqs[self.rep_id[slot]] == seq:
                return slot
            slot = self.next_in_bucket[slot]
        return -1

    def add(mut self, h: UInt64, id: Int, seqs: List[List[UInt8]], salt: Int = 0):
        """Inserts `id` if no identical `(seq, salt)` representative is already present."""
        if self.find_slot(h, seqs[id], seqs, salt) >= 0:
            return
        var slot = len(self.rep_id)
        var head = self.buckets.get(h, -1)
        self.next_in_bucket.append(head)
        self.rep_id.append(id)
        self.rep_salt.append(salt)
        self.buckets[h] = slot

    def get_or_add_slot(mut self, h: UInt64, id: Int, seqs: List[List[UInt8]], salt: Int = 0) -> Int:
        """Returns existing representative slot or inserts `id` and returns its new slot."""
        var found = self.find_slot(h, seqs[id], seqs, salt)
        if found >= 0:
            return found
        var slot = len(self.rep_id)
        var head = self.buckets.get(h, -1)
        self.next_in_bucket.append(head)
        self.rep_id.append(id)
        self.rep_salt.append(salt)
        self.buckets[h] = slot
        return slot
