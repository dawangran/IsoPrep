"""Resolve the two cell barcodes and raw UMI in an oriented IsoPrep read.

All positions are zero-based coordinates of the observed sequence. Keep the observation
between the flanking tags intact, including a one-base insertion or deletion.
"""
from __future__ import annotations

import re
from array import array
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from typing import Optional


TAG1 = "CTACGATCCGACTTTCTGCG"
TAG2 = "CCTTCC"
TAG3 = "CGATG"
BASES = "ACGT"
SEGMENT_LENGTHS = (10, 9, 11)
MIN_POLY_T = "T" * 10
TAIL_MODES = ("one-break", "exact10")
_NON_T = re.compile("[^Tt]")
_BASE_SET = frozenset(BASES)


def _end_of_ts(sequence, end):
    hit = _NON_T.search(sequence, end)
    return hit.start() if hit else len(sequence)


def _poly_t_end(sequence, umi_start):
    start = umi_start + 10
    end = start + len(MIN_POLY_T)
    if sequence[start:end].upper() != MIN_POLY_T:
        return None
    return _end_of_ts(sequence, end)


def _tail_bounds(sequence, umi_start, tail_mode):
    """Class, conservative cut, and optional cut beyond the interrupted T run."""
    end = _poly_t_end(sequence, umi_start)
    if end is not None:
        return "EXACT10", end, None
    if tail_mode == "one-break":
        start = umi_start + 10
        window = sequence[start:start+11].upper()
        if len(window) == 11 and window.startswith("TT") and window.count("T") == 10:
            first_non_t = len(window) - len(window.lstrip("T"))
            if window[first_non_t] in "ACG":
                return "ONE_BREAK", start + first_non_t, _end_of_ts(sequence, start + 11)
    return "", None, None


def _barcode_index(words):
    """Map observed 9/10/11-mers to all nearest whitelist words within one edit."""
    neighbours = {}
    for word in sorted(words):
        exact = (word,)
        neighbours[word] = exact
        variants = set()
        for i, ch in enumerate(word):
            variants.add(word[:i] + word[i+1:])
            for base in BASES:
                if base != ch:
                    variants.add(word[:i] + base + word[i+1:])
        for i in range(11):
            for base in BASES:
                variants.add(word[:i] + base + word[i:])
        for variant in variants:
            # Exact entries take precedence. All single-candidate neighbours
            # of this word can share one tuple, including across forked workers.
            if variant not in words:
                prior = neighbours.get(variant)
                neighbours[variant] = prior + exact if prior else exact
    return neighbours


def _tag_forms(tag):
    forms = set()
    for i, ch in enumerate(tag):
        forms.add(tag[:i] + tag[i+1:])
        for base in BASES:
            if base != ch:
                forms.add(tag[:i] + base + tag[i+1:])
    for i in range(len(tag) + 1):
        for base in BASES:
            forms.add(tag[:i] + base + tag[i:])
    return forms


_SHORT_TAGS = tuple((tag, _tag_forms(tag)) for tag in (TAG2, TAG3))

_TAG1_MAX_EDITS = 4


@lru_cache(maxsize=1)
def _long_tag_machine():
    """Compile the semi-global TAG1 search once per process.

    A state has one bitset for each edit limit. Bit j in level d means that
    TAG1[:j] can end here with at most d edits. Bit zero stays set at every
    text position, so a new alignment can start anywhere in the read.
    """
    full_tag = 1 << len(TAG1)
    prefix_mask = (full_tag << 1) - 1
    columns = {ord(base): i for i, base in enumerate(BASES)}
    codes = bytes(columns.get(i, len(BASES)) for i in range(256))
    matches = [sum(1 << (j+1) for j, base in enumerate(TAG1) if base == letter)
               for letter in BASES] + [0]  # fifth column for ambiguous bases

    # Before the first read base, only deletions can consume a TAG1 prefix.
    initial = tuple((1 << (d+1)) - 1 for d in range(_TAG1_MAX_EDITS+1))
    states = [initial]
    ids = {initial: 0}
    transitions = [array("I") for _ in matches]
    distances = bytearray()
    for state in states:  # append newly reachable states in breadth-first order
        distance = next((d for d, level in enumerate(state) if level & full_tag),
                        _TAG1_MAX_EDITS+1)
        distances.append(distance)
        for column, match in enumerate(matches):
            following = []
            previous_lower = current_lower = 0
            for previous in state:
                # Exact match extends a prefix. One edit can consume only the
                # text base, only a tag base, or both (substitution).
                exact = (previous << 1) & match
                edits = previous_lower | ((previous_lower | current_lower) << 1)
                current = (1 | exact | edits) & prefix_mask
                following.append(current)
                previous_lower, current_lower = previous, current
            key = tuple(following)
            target = ids.get(key)
            if target is None:
                target = len(states)
                ids[key] = target
                states.append(key)
            transitions[column].append(target)
    return codes, transitions, bytes(distances)


def _long_tag_ends(seq, last_end):
    """Yield the minimum TAG1 edit distance at each supported end, in read order."""
    codes, transitions, distances = _long_tag_machine()
    state = 0
    for end, base in enumerate(seq[:last_end].encode("ascii", "replace").translate(codes), 1):
        state = transitions[base][state]
        if distances[state] <= _TAG1_MAX_EDITS:
            yield end, distances[state]


def _short_hits(seq, start, tag_info, allow_edit):
    tag, forms = tag_info
    size = len(tag)
    if seq.startswith(tag, start):
        yield start + size, 0
    if allow_edit:
        for length in (size, size-1, size+1):
            end = start + length
            if end <= len(seq) and seq[start:end] in forms:
                yield end, 1


def _segment_status(observed, corrected):
    if observed == corrected:
        return "EXACT"
    return {9: "DEL1", 10: "SUB1", 11: "INS1"}[len(observed)]


@dataclass
class LayoutCall:
    status: str
    rule: str = ""
    cb1: Optional[str] = None
    cb2: Optional[str] = None
    cb1_start: Optional[int] = None
    cb2_start: Optional[int] = None
    cb1_end: Optional[int] = None
    cb2_end: Optional[int] = None
    cb1_raw: Optional[str] = None
    cb2_raw: Optional[str] = None
    cb1_status: str = ""
    cb2_status: str = ""
    anchor_edits: tuple = ()
    umi: Optional[str] = None
    umi_start: Optional[int] = None
    umi_status: str = "UNCALLED"
    umi_risk: bool = False
    insert_start: Optional[int] = None
    tail_class: str = ""
    alternate_insert_start: Optional[int] = None
    tied_candidates: tuple = ()


class BarcodeLayout:
    """Build once per whitelist, then call on each oriented 5' read window."""

    def __init__(self, whitelist, valid_pairs=None, tail_mode="one-break"):
        if tail_mode not in TAIL_MODES:
            raise ValueError(f"Unknown tail mode {tail_mode!r}")
        self.tail_mode = tail_mode
        self.words = frozenset(w.strip().upper() for w in whitelist)
        if not self.words or any(len(w) != 10 or set(w) - set(BASES) for w in self.words):
            raise ValueError("Whitelist must contain 10-base A/C/G/T barcodes")
        self.index = _barcode_index(self.words)
        _long_tag_machine()
        self.pairs = None
        if valid_pairs is not None:
            self.pairs = set()
            for pair in valid_pairs:
                word = pair if isinstance(pair, str) else "".join(pair)
                word = word.strip().upper()
                if len(word) != 20 or set(word) - set(BASES):
                    raise ValueError("Valid cell barcodes must be 20-base A/C/G/T sequences")
                self.pairs.add(word)

    @staticmethod
    def find_insert_start(sequence, umi_start, tail_mode="one-break"):
        """Return the conservative cut for the specified tail mode, or None for an empty insert."""
        if tail_mode not in TAIL_MODES:
            raise ValueError(f"Unknown tail mode {tail_mode!r}")
        _, end, _ = _tail_bounds(sequence, umi_start, tail_mode)
        return end if end is not None and end < len(sequence) else None

    def _resolve(self, seq, layouts, rule):
        # layout = (cb1_start, cb1_end, cb2_start, cb2_end, umi_start, edits)
        best = 100
        winners = []
        unsupported_pair = False
        for start1, end1, start2, end2, umi, edits in layouts:
            raw1 = seq[start1:end1].upper()
            raw2 = seq[start2:end2].upper()
            cand1 = self.index.get(raw1)
            cand2 = self.index.get(raw2)
            if not cand1 or not cand2:
                continue
            cb_edits = int(raw1 != cand1[0]) + int(raw2 != cand2[0])
            cost = sum(edits) + cb_edits
            # A fourth tag edit is allowed only with two unchanged whitelist CBs.
            budget = 3 if cb_edits else 4
            if cost > best or cost > budget:
                continue
            for cb1, cb2 in product(cand1, cand2):
                if self.pairs is not None and cb1 + cb2 not in self.pairs:
                    unsupported_pair = True
                    continue
                if cost < best:
                    winners.clear()
                    best = cost
                winners.append((cb1, cb2, start1, end1, start2, end2, umi, edits))
        if not winners:
            return LayoutCall("INVALID_PAIR" if unsupported_pair else "NO_MATCH", rule)
        if len(winners) > 1:
            pair = winners[0][:2]
            if any(w[:2] != pair for w in winners[1:]):
                tied = sorted({(w[0] + w[1], w[6]) for w in winners})
                return LayoutCall("AMBIGUOUS_CB", rule, tied_candidates=tuple(tied))
        cb1, cb2, start1, end1, start2, end2, umi, edits = winners[0]
        call = LayoutCall("OK", rule, cb1, cb2, start1, start2, end1, end2,
                          seq[start1:end1].upper(), seq[start2:end2].upper(), anchor_edits=edits)
        call.cb1_status = _segment_status(call.cb1_raw, cb1)
        call.cb2_status = _segment_status(call.cb2_raw, cb2)
        # A unique whitelist pair does not imply unique physical barcode spans.
        # Leave positions/observations absent if equally good layouts disagree.
        if len(winners) > 1:
            for idx, label in ((2, "cb1"), (4, "cb2")):
                if any(w[idx:idx+2] != winners[0][idx:idx+2] for w in winners[1:]):
                    for suffix in ("_start", "_end", "_raw"):
                        setattr(call, label + suffix, None)
                    setattr(call, label + "_status", "AMBIGUOUS_SPAN")
            ends = {w[6] for w in winners}
            # A tied UMI start is not sufficient evidence to repair its physical
            # boundary, even if both plausible starts sit next to a T run.
            if len(ends) != 1:
                call.status = call.umi_status = "AMBIGUOUS_UMI"
                return call
        observed = seq[umi:umi+10].upper()
        if len(observed) != 10 or not _BASE_SET.issuperset(observed):
            call.status = call.umi_status = "INVALID_UMI"
            return call
        call.tail_class, tail_end, call.alternate_insert_start = _tail_bounds(seq, umi, self.tail_mode)
        if tail_end is None:
            call.status = call.umi_status = "NO_POLYT"
            return call
        call.umi_start = umi
        call.umi = observed
        call.umi_status = "OK"
        # If the final G of TAG3 was lost, a leading UMI G can impersonate it.
        # A terminal T in the apparent UMI makes this alternative consistent
        # with the downstream T run. Keep this observable risk separate.
        call.umi_risk = edits[2] == 0 and observed.endswith("T")
        call.insert_start = tail_end if tail_end < len(seq) else None
        return call

    def _layouts(self, seq, first_ends, approximate):
        if not approximate:
            # Exact tag geometry locks the caller even when neither barcode can
            # be corrected. Do not filter these layouts against the whitelist.
            for start1, e1 in first_ends:
                for len1 in SEGMENT_LENGTHS:
                    end1 = start1 + len1
                    if seq.startswith(TAG2, end1):
                        start2 = end1 + len(TAG2)
                        for len2 in SEGMENT_LENGTHS:
                            end2 = start2 + len2
                            if seq.startswith(TAG3, end2):
                                yield start1, end1, start2, end2, end2+len(TAG3), (e1, 0, 0)
            return

        # Any corrected CB limits the entire layout to three edits; use the
        # fourth edit only for layouts with two exact whitelist barcodes.
        for start1, e1 in first_ends:
            first_index = self.words if e1 >= 3 else self.index
            for len1 in ((10,) if e1 >= 3 else SEGMENT_LENGTHS):
                end1 = start1 + len1
                first = seq[start1:end1]
                if first not in first_index:
                    continue
                first_corrected = first not in self.words
                spent = e1 + first_corrected
                budget = 3 if first_corrected else 4
                for start2, e2 in _short_hits(seq, end1, _SHORT_TAGS[0], spent < budget):
                    used = spent + e2
                    second_index = self.words if used >= 3 else self.index
                    for len2 in ((10,) if used >= 3 else SEGMENT_LENGTHS):
                        end2 = start2 + len2
                        second = seq[start2:end2]
                        if second not in second_index:
                            continue
                        second_corrected = second not in self.words
                        final_budget = 3 if second_corrected else budget
                        allow_edit = used + second_corrected < final_budget
                        for umi, e3 in _short_hits(seq, end2, _SHORT_TAGS[1], allow_edit):
                            yield start1, end1, start2, end2, umi, (e1, e2, e3)

    def call(self, sequence):
        # Bound anchor searches to the 5' window. The UMI and its tail may
        # continue beyond that window, so resolve them on the original read.
        seq = sequence[:120].upper()
        # Test the strongest structural observation before considering any edit
        # in a tag. This lock also applies to rejected or ambiguous CBs.
        exact_ends = []
        a = seq.find(TAG1)
        while a >= 0:
            exact_ends.append((a + len(TAG1), 0))
            a = seq.find(TAG1, a + 1)
        exact = list(self._layouts(seq, exact_ends, False))
        if exact:
            return self._resolve(sequence, exact, "EXACT_TAGS")
        # Minimum lengths following TAG1: 9+5+9+4 bases for both CBs and tags.
        first_ends = _long_tag_ends(seq, len(seq)-27)
        return self._resolve(sequence, self._layouts(seq, first_ends, True), "ANCHORED")
