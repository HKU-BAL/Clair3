"""Regression tests for issue #505: PAR BED exemption applied one position early.

The --par_regions_bed file is BED (0-based, half-open), while VCF/POS values
passed to the haploid decider are 1-based. A BED interval chrX 10 20 therefore
covers 1-based positions 11..20; positions 10 and 21 stay haploid for a male.
"""
import gzip
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from preprocess import MergeVcf as merge_vcf
from preprocess import SortVcf as sort_vcf


def _args(**overrides):
    values = dict(
        haploid_precise=False,
        haploid_sensitive=False,
        gender="male",
        par_regions_bed="EMPTY",
    )
    values.update(overrides)
    return SimpleNamespace(**values)


def _vcf_row(pos, gt="1/1", chrom="chrX", qual="30"):
    return "\t".join([chrom, str(pos), ".", "A", "C", qual, "PASS", ".",
                      "GT:GQ:DP", f"{gt}:30:20"]) + "\n"


class ParBedIssue505Test(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmpdir = Path(self._tmp.name)
        self._bed_counter = 0

    def bed(self, text, name=None):
        self._bed_counter += 1
        path = self.tmpdir / (name or f"par_{self._bed_counter}.bed")
        path.write_text(text)
        return str(path)

    def decider(self, bed_text=None, **arg_overrides):
        par_bed = self.bed(bed_text) if bed_text is not None else arg_overrides.pop(
            "par_regions_bed", "EMPTY")
        args = _args(par_regions_bed=par_bed, **arg_overrides)
        return merge_vcf.haploid_mode_decider(args)

    # ---- exact issue repro -------------------------------------------------

    def test_issue_example_positions_9_10_11_19_20_21(self):
        decide = self.decider("chrX\t10\t20\n")
        observed = [(p, decide("chrX", p)) for p in (9, 10, 11, 19, 20, 21)]
        self.assertEqual(observed, [
            (9, "precise"),
            (10, "precise"),
            (11, None),
            (19, None),
            (20, None),
            (21, "precise"),
        ])

    def test_decider_matches_is_position_in_bed_for_every_base(self):
        from shared.interval_tree import bed_tree_from, is_position_in_bed
        bed = self.bed("chrX\t10\t20\n")
        tree = bed_tree_from(bed)
        decide = self.decider("chrX\t10\t20\n")
        for pos in range(1, 31):
            in_par = is_position_in_bed(tree, "chrX", pos)
            self.assertEqual(decide("chrX", pos), None if in_par else "precise",
                             msg=f"pos={pos}")

    # ---- interval geometry -------------------------------------------------

    def test_adjacent_and_single_base_intervals(self):
        decide = self.decider("chrX\t10\t20\nchrX\t20\t30\n")
        expected = {
            9: "precise", 10: "precise", 11: None, 19: None, 20: None,
            21: None, 30: None, 31: "precise",
        }
        self.assertEqual({p: decide("chrX", p) for p in expected}, expected)

        single = self.decider("chrX\t10\t11\n")
        self.assertEqual(
            {p: single("chrX", p) for p in (10, 11, 12)},
            {10: "precise", 11: None, 12: "precise"},
        )

    def test_disjoint_intervals(self):
        decide = self.decider("chrX\t10\t20\nchrX\t40\t50\n")
        expected = {
            10: "precise", 11: None, 20: None, 21: "precise",
            40: "precise", 41: None, 50: None, 51: "precise",
        }
        self.assertEqual({p: decide("chrX", p) for p in expected}, expected)

    def test_comments_and_multiple_contigs(self):
        bed_text = (
            "# GRCh38-like PAR table\n"
            "chrX\t10\t20\n"
            "chrY\t5\t8\n"
            "X\t30\t35\n"
            "Y\t40\t45\n"
            "chr1\t1\t100\n"
        )
        decide = self.decider(bed_text)
        expected = {
            ("chrX", 10): "precise",
            ("chrX", 11): None,
            ("chrX", 20): None,
            ("chrX", 21): "precise",
            ("chrY", 5): "precise",
            ("chrY", 6): None,
            ("chrY", 8): None,
            ("chrY", 9): "precise",
            ("X", 30): "precise",
            ("X", 31): None,
            ("X", 35): None,
            ("X", 36): "precise",
            ("Y", 40): "precise",
            ("Y", 41): None,
            ("Y", 45): None,
            ("Y", 46): "precise",
            # Autosomes are never switched to haploid by --gender male.
            ("chr1", 50): None,
            ("chr2", 15): None,
        }
        self.assertEqual({k: decide(*k) for k in expected}, expected)

    def test_bed_contig_naming_must_match_vcf_contig(self):
        # Documented limitation in docs/gender_option.md: a chr-prefixed BED does
        # not match bare X/Y contig names, so PAR exemption silently does not apply.
        # A leading comment keeps the plain-text BED from accidentally matching
        # pigz's zlib-header magic bytes (a pre-existing bed_tree_from quirk).
        decide = self.decider("chrX\t10\t20\n")
        self.assertEqual(decide("X", 15), "precise")
        bare = self.decider("# bare naming\nX\t10\t20\n")
        self.assertIsNone(bare("X", 15))

    # ---- empty / absent BED ------------------------------------------------

    def test_empty_or_absent_bed_applies_haploid_to_whole_sex_chromosome(self):
        empty_file = self.bed("")
        comments_only = self.bed("# no intervals here\n")
        for par_bed in ("EMPTY", "", None, empty_file, comments_only):
            with self.subTest(par_regions_bed=par_bed):
                decide = self.decider(par_regions_bed=par_bed)
                for pos in (10, 11, 20):
                    self.assertEqual(decide("chrX", pos), "precise")
                    self.assertEqual(decide("chrY", pos), "precise")
                self.assertIsNone(decide("chr1", pos))

    # ---- gender global-flag precedence ------------------------------------

    def test_global_haploid_precise_takes_precedence_over_par(self):
        decide = self.decider("chrX\t10\t20\n", haploid_precise=True)
        for contig in ("chrX", "chr1"):
            for pos in (10, 11, 15, 20, 21):
                self.assertEqual(decide(contig, pos), "precise")

    def test_global_haploid_sensitive_takes_precedence_over_par(self):
        decide = self.decider("chrX\t10\t20\n", haploid_sensitive=True)
        for contig in ("chrX", "chr1"):
            for pos in (10, 11, 15, 20, 21):
                self.assertEqual(decide(contig, pos), "sensitive")

    def test_precise_wins_when_both_global_flags_set(self):
        decide = self.decider("chrX\t10\t20\n",
                              haploid_precise=True, haploid_sensitive=True)
        self.assertEqual(decide("chrX", 15), "precise")
        self.assertEqual(decide("chr1", 15), "precise")

    def test_gender_unknown_and_female_remain_diploid(self):
        bed = self.bed("chrX\t10\t20\nchrY\t10\t20\n")
        for gender in ("unknown", "female"):
            with self.subTest(gender=gender):
                decide = self.decider(par_regions_bed=bed, gender=gender)
                for contig in ("chrX", "chrY", "chr1"):
                    for pos in (10, 11, 15, 20, 21):
                        self.assertIsNone(decide(contig, pos))

    def test_male_without_bed_marks_all_sex_chromosome_positions_haploid(self):
        decide = self.decider(par_regions_bed="EMPTY")
        for contig in ("chrX", "X", "chrY", "Y"):
            for pos in (10, 11, 20, 21):
                self.assertEqual(decide(contig, pos), "precise")
        self.assertIsNone(decide("chr1", 11))

    # ---- SortVcf / MergeVcf integration -----------------------------------

    def test_sortvcf_postprocess_uses_the_same_fixed_decider(self):
        self.assertIs(sort_vcf.haploid_mode_decider,
                      merge_vcf.haploid_mode_decider)
        bed = self.bed("chrX\t10\t20\n")
        args = _args(par_regions_bed=bed, print_ref_calls=False, qual=2)
        decide = sort_vcf.haploid_mode_decider(args)

        # Outside PAR (pos 10, 21) haploid precise collapses 0/1 to dropped ("")
        # and 1/1 to haploid "1"; inside PAR (pos 20) records stay diploid.
        self.assertEqual(
            sort_vcf.postprocess_row_with_params(args, _vcf_row(10, "0/1"), decide),
            "",
        )
        inside = sort_vcf.postprocess_row_with_params(args, _vcf_row(20, "0/1"), decide)
        self.assertIn("\t0/1:30:20", inside)
        outside_hom = sort_vcf.postprocess_row_with_params(args, _vcf_row(21, "1/1"), decide)
        self.assertIn("\t1:30:20", outside_hom)

    def test_mergevcf_end_to_end_uses_fixed_decider(self):
        bed = self.bed("chrX\t10\t20\n")
        full_alignment = self.tmpdir / "full_alignment.vcf.gz"
        pileup = self.tmpdir / "pileup.vcf.gz"
        output = self.tmpdir / "merged.vcf"
        header = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        )
        # full-alignment: 10/21 outside PAR, 11/20 inside PAR.
        with gzip.open(full_alignment, "wt") as handle:
            handle.write(header)
            for pos in (10, 11, 20, 21):
                handle.write(_vcf_row(pos, "1/1"))
        # pileup: 15 inside PAR, 22 outside PAR.
        with gzip.open(pileup, "wt") as handle:
            handle.write(header)
            for pos in (15, 22):
                handle.write(_vcf_row(pos, "1/1"))

        args = _args(
            par_regions_bed=bed,
            output_fn=str(output),
            full_alignment_vcf_fn=str(full_alignment),
            pileup_vcf_fn=str(pileup),
            ctgName="chrX",
            qual=2,
            print_ref_calls=False,
            gvcf=False,
        )
        merge_vcf.MergeVcf(args)

        records = {}
        with open(output) as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                records[int(fields[1])] = fields[9].split(":")[0]
        self.assertEqual(records, {
            10: "1",      # outside PAR -> haploid
            11: "1/1",    # inside PAR  -> diploid
            15: "1/1",    # inside PAR  -> diploid
            20: "1/1",    # last base of PAR -> diploid
            21: "1",      # first base after PAR -> haploid
            22: "1",      # outside PAR -> haploid
        })


if __name__ == "__main__":
    unittest.main()
