import random
import unittest

from IsoPrep.bin.barcode_layout import BarcodeLayout, TAG1, TAG2, TAG3, _long_tag_ends


CB1 = "TGTAATCCAT"
CB2 = "CAGCGCCTTG"
UMI = "AACCGGTTAC"


def read(cb1=CB1, cb2=CB2, tag1=TAG1, tag2=TAG2, tag3=TAG3, umi=UMI, tail="T" * 11):
    return "CGACATGG" + tag1 + cb1 + tag2 + cb2 + tag3 + umi + tail + "ACCGGT"


class LayoutTests(unittest.TestCase):
    def setUp(self):
        self.caller = BarcodeLayout([CB1, CB2])

    def test_observed_boundaries_and_cDNA_follow_the_read(self):
        for cb2, status in [(CB2, "EXACT"), (CB2[:-1], "DEL1"), (CB2[:-1]+"A"+CB2[-1], "INS1")]:
            seq = read(cb2=cb2)
            call = self.caller.call(seq)
            self.assertEqual((call.status, call.cb1, call.cb2, call.umi),
                             ("OK", CB1, CB2, UMI))
            self.assertEqual(call.cb2_status, status)
            self.assertEqual(seq[call.cb2_start:call.cb2_end], cb2)
            self.assertEqual(seq[call.umi_start:call.umi_start + 10], UMI)
            self.assertEqual(seq[call.insert_start:], "ACCGGT")

    def test_one_deletion_with_two_origins_needs_trusted_pair(self):
        first, second, obs = "GATGTAGGTC", "GAATGTAGGC", "GATGTAGGC"
        wl = (first, second, CB2)
        seq = read(cb1=obs)
        tie = BarcodeLayout(wl).call(seq)
        self.assertEqual(tie.status, "AMBIGUOUS_CB")
        self.assertEqual(tie.tied_candidates, tuple(sorted([(first + CB2, seq.index(UMI)),
                                                           (second + CB2, seq.index(UMI))])))
        call = BarcodeLayout(wl, {second + CB2}).call(seq)
        self.assertEqual((call.status, call.cb1), ("OK", second))
        self.assertEqual(call.tied_candidates, ())
        self.assertEqual(BarcodeLayout(wl, []).call(seq).status, "INVALID_PAIR")
        self.assertEqual(BarcodeLayout(wl, [first+CB2, second+CB2]).call(seq).status, "AMBIGUOUS_CB")

    def test_exact_tag_geometry_is_locked_with_no_match(self):
        call = self.caller.call(read(cb1="TTTTTTTTTT"))
        self.assertEqual((call.rule, call.status, call.cb1), ("EXACT_TAGS", "NO_MATCH", None))

    def test_full_long_tag_supported_by_exact_barcodes(self):
        seq = read(tag1="A"+TAG1[1:8]+"G"+TAG1[9:11]+TAG1[12:])
        call = self.caller.call(seq)
        self.assertEqual((call.status, call.cb1, call.cb2), ("OK", CB1, CB2))
        self.assertGreaterEqual(call.anchor_edits[0], 2)

    def test_fourth_anchor_edit_requires_two_exact_barcodes(self):
        # Force the approximate path with two substitutions in TAG1.
        tag1 = TAG1[:1] + "A" + TAG1[2:5] + "C" + TAG1[6:]
        tag2 = TAG2[:2] + "A" + TAG2[3:]
        tag3 = TAG3[:2] + "T" + TAG3[3:]
        passing = self.caller.call(read(tag1=tag1, tag2=tag2, tag3=tag3))
        self.assertEqual((passing.status, passing.anchor_edits), ("OK", (2, 1, 1)))
        for substitutions in ({"cb1": CB1[:4] + "C" + CB1[5:]},
                              {"cb2": CB2[:3] + "G" + CB2[4:]}):
            with self.subTest(substitutions):
                self.assertEqual(self.caller.call(read(tag1=tag1, **substitutions)).status, "OK")
                self.assertEqual(self.caller.call(read(tag1=tag1, tag2=tag2, **substitutions)).status,
                                 "NO_MATCH")

    def test_umi_risk_when_a_leading_umi_g_can_replace_a_tag_base(self):
        # The last G of the tag is gone. Leading G in the raw UMI reconstructs
        # a perfect apparent tag. Strict UMI mode can abstain using the risk flag.
        call = self.caller.call(read(tag3=TAG3[:-1], umi="GGAATCTTCG"))
        self.assertEqual((call.status, call.cb2, call.umi_risk), ("OK", CB2, True))
        self.assertNotEqual(call.umi, "GGAATCTTCG")

    def test_exact10_tail_starts_after_the_last_umi_base(self):
        umi = UMI[:-1] + "T"
        exact = BarcodeLayout([CB1, CB2], tail_mode="exact10")
        for tail, expected in [("T"*9, "NO_POLYT"), ("T"*5+"C"+"T"*12, "NO_POLYT"),
                               ("T"*10, "OK"), ("t"*18, "OK")]:
            with self.subTest(tail=tail):
                seq = read(umi=umi, tail=tail)
                call = exact.call(seq)
                self.assertEqual((call.status, call.cb1, call.cb2), (expected, CB1, CB2))
                if expected == "OK":
                    self.assertEqual((call.umi, seq[call.insert_start:]), (umi, "ACCGGT"))
                else:
                    self.assertIsNone(call.umi)
                    self.assertIsNone(call.insert_start)

    def test_single_interruption_is_anchored_and_keeps_the_first_non_t(self):
        prefix = read().split(UMI)[0] + UMI
        start = len(prefix)
        for run in range(2, 10):
            for base in "aCg":
                with self.subTest(run=run, base=base):
                    tail = "t"*run + base + "T"*(10-run) + "tt"
                    seq = prefix + tail + "GA"
                    call = self.caller.call(seq)
                    self.assertEqual((call.status, call.umi, call.tail_class), ("OK", UMI, "ONE_BREAK"))
                    self.assertEqual(call.insert_start, start + run)
                    self.assertEqual(call.alternate_insert_start, start + len(tail))
                    self.assertEqual(self.caller.find_insert_start(seq, start-10), start + run)
                    self.assertIsNone(BarcodeLayout.find_insert_start(seq, start-10, "exact10"))
        for tail in ("T"*9, "TTATT" + "T"*5, "C"+"T"*20, "TG"+"T"*20,
                     "TTGG"+"T"*20, "TTN"+"T"*20, "TTR"+"T"*20):
            with self.subTest(tail=tail):
                call = self.caller.call(prefix + tail)
                self.assertEqual((call.status, call.cb1, call.cb2, call.tail_class),
                                 ("NO_POLYT", CB1, CB2, ""))
                self.assertIsNone(call.umi)
                self.assertIsNone(call.insert_start)
                self.assertIsNone(call.alternate_insert_start)

    def test_contiguous_tail_takes_precedence_and_empty_alternate_is_a_coordinate(self):
        prefix = read().split(UMI)[0] + UMI
        exact = self.caller.call(prefix + "T"*10 + "G" + "T"*20)
        self.assertEqual((exact.tail_class, exact.insert_start, exact.alternate_insert_start),
                         ("EXACT10", len(prefix)+10, None))
        seq = prefix + "TTG" + "T"*8
        interrupted = self.caller.call(seq)
        self.assertEqual((interrupted.tail_class, interrupted.insert_start, interrupted.alternate_insert_start),
                         ("ONE_BREAK", len(prefix)+2, len(seq)))

    def test_truncated_and_noncanonical_umi_retain_only_cb(self):
        start = read().index(TAG3, 40) + len(TAG3)
        seq = read()[:start+7]
        call = self.caller.call(seq)
        self.assertEqual((call.status, call.cb1, call.umi), ("INVALID_UMI", CB1, None))
        self.assertEqual(self.caller.call(read(umi="AACCGGNTAC")).status, "INVALID_UMI")
        self.assertIsNone(self.caller.find_insert_start(read()[:start+15], start))

    def test_long_anchor_matches_semiglobal_edit_distance(self):
        rng = random.Random(528)
        examples = [TAG1, "", "N" * 80, TAG1 + "N" + TAG1,
                    "TTACGCGAA" + TAG1[:8]+"A"+TAG1[8:] + "ACGGTNAGCT"]
        for changes in range(7):
            for _ in range(10):
                tag = list(TAG1)
                for _ in range(changes):
                    i = rng.randrange(len(tag))
                    tag[i:i+1] = rng.choice(("", "N", "A", "GT"))
                examples.append("GANT" + "".join(tag) + "TACN")
        for observed in examples:
            row = [0] * (len(observed)+1)
            for ref in TAG1:
                following = [row[0]+1]
                for i, base in enumerate(observed):
                    following.append(min(following[i]+1, row[i+1]+1, row[i]+(base!=ref)))
                row = following
            for stop in (len(observed), len(observed)//2):
                oracle = [(i, val) for i, val in enumerate(row[:stop+1]) if val <= 4]
                self.assertEqual(list(_long_tag_ends(observed, stop)), oracle)


if __name__ == "__main__":
    unittest.main()
