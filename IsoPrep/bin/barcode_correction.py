"""Substitution correction from exact-layout reads and held-out pair evidence."""
from functools import lru_cache

from .barcode_layout import BASES, TAG2, TAG3, LayoutCall, _tail_bounds
from .rescue_evidence import _edit2_words, _exclusive_h2, _geometry, _hamming2


def _substitutions(word):
    for i, original in enumerate(word):
        for base in BASES:
            if base != original:
                yield word[:i] + base + word[i+1:]


class EvidenceCorrection:
    def __init__(self, caller, outside_count, strict_umi=False, resolve_supported_ties=False):
        self.caller = caller
        self.outside_count = outside_count
        self.strict_umi = strict_umi
        self.resolve_supported_ties = resolve_supported_ties

        @lru_cache(maxsize=4096)
        def exact_neighbours(word):
            # In the native index an exact entry hides any one-edit neighbours.
            return tuple(other for other in _substitutions(word) if other in caller.words)

        @lru_cache(maxsize=32768)
        def hamming_rivals(raw):
            found = set()
            for one in _substitutions(raw):
                words = exact_neighbours(one) if one in caller.words else caller.index.get(one, ())
                found.update(w for w in words if _hamming2(raw, w))
            return tuple(sorted(found))

        @lru_cache(maxsize=32768)
        def edit_options(raw):
            options = _edit2_words(raw, caller.index)
            return options, tuple(w for w in options if _hamming2(raw, w))

        self.hamming_rivals = hamming_rivals
        self.edit_options = edit_options

    def apply(self, seq, result, group):
        if result.rule != "EXACT_TAGS":
            return result
        near = result.status == "OK" and (result.cb1_status, result.cb2_status) in (
            ("EXACT", "SUB1"), ("SUB1", "EXACT"))
        if not near and result.status != "NO_MATCH":
            return result
        geometry = _geometry(seq, self.caller, self.strict_umi)
        if geometry is None:
            return result
        first, second, half, umi, u, risk, tail, cut = geometry
        raw = first if half == 1 else second
        if any(base not in BASES for base in raw):
            return result

        def pair(word):
            return word + second if half == 1 else first + word

        if near:
            if not any(self.outside_count(pair(w), group) for w in self.hamming_rivals(raw)):
                return result
            return LayoutCall("H1_CONFLICT", "SUB1_RIVAL_SUPPORTED",
                              cb1_start=result.cb1_start, cb2_start=result.cb2_start,
                              cb1_end=result.cb1_end, cb2_end=result.cb2_end,
                              cb1_raw=first, cb2_raw=second, anchor_edits=result.anchor_edits)

        options, h2 = self.edit_options(raw)
        if not h2 or (len(h2) > 1 and not self.resolve_supported_ties):
            return result
        if self.caller.pairs is not None and any(pair(w) not in self.caller.pairs for w in options):
            return result
        word = h2[0]
        rule = "SUB2_UNIQUE"
        if len(options) > 1:
            word = _exclusive_h2(options, h2, lambda w: self.outside_count(pair(w), group))
            if word is None:
                return result
            rule = "SUB2_MULTI_SUPPORTED" if len(h2) > 1 else "SUB2_UMI_SUPPORTED"
        end2 = u - len(TAG3)
        start2 = end2 - len(second)
        end1 = start2 - len(TAG2)
        start1 = end1 - len(first)
        left, right = (word, second) if half == 1 else (first, word)
        alternate = _tail_bounds(seq, u, self.caller.tail_mode)[2] if tail == "ONE_BREAK" else None
        return LayoutCall("OK", rule, left, right, start1, start2, end1, end2, first, second,
                          cb1_status="SUB2" if half == 1 else "EXACT",
                          cb2_status="EXACT" if half == 1 else "SUB2", anchor_edits=(0, 0, 0),
                          umi=umi, umi_start=u, umi_status="OK", umi_risk=bool(risk),
                          insert_start=cut, tail_class=tail, alternate_insert_start=alternate)
