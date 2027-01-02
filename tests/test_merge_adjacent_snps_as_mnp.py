"""Regression tests for MergeAdjacentSNPsAsMNP (issue #407)."""
import os
import tempfile
import unittest

from postprocess import MergeAdjacentSNPsAsMNP as mnp

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##INFO=<ID=P,Number=0,Type=Flag,Description=\"PASS flag\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
)


def var_line(pos, ref, alt, gt, qual="30", filt="PASS", gq="30", dp="20",
             ad="10,10", af="0.5", pl="30,0,30", ps=None, info="P",
             chrom="chr1"):
    keys = ["GT", "GQ", "DP", "AD", "AF", "PL"]
    values = [gt, gq, dp, ad, af, pl]
    if ps is not None:
        keys.append("PS")
        values.append(ps)
    return "\t".join([
        chrom, str(pos), ".", ref, alt, qual, filt, info,
        ":".join(keys), ":".join(values),
    ]) + "\n"


def read_records(path):
    records = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            records.append(line.rstrip("\n").split("\t"))
    return records


def apply_variants(reference, offset, records):
    """Apply non-overlapping records to a reference slice and return the haplotype."""
    result = []
    cursor = 0
    for fields in records:
        pos = int(fields[1])
        ref = fields[3]
        alt = fields[4]
        index = pos - offset
        result.append(reference[cursor:index])
        result.append(alt)
        cursor = index + len(ref)
    result.append(reference[cursor:])
    return "".join(result)


class MergeAdjacentSNPsAsMNPTest(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = self.directory.name
        self.input = os.path.join(self.root, "input.vcf")
        self.output = os.path.join(self.root, "output.vcf")

    def merge(self, lines, max_gap=0, min_run=2, force=False, mapping=None):
        with open(self.input, "w") as handle:
            handle.write(HEADER + "".join(lines))
        merged, _ = mnp.merge_vcf(self.input, self.output, max_gap=max_gap,
                                  min_run=min_run, force=force, mapping_fn=mapping)
        return merged, read_records(self.output)

    def test_haploid_adjacent_snps_are_merged(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "1", qual="30", gq="30", dp="20", ad="0,20", af="1.0"),
            var_line(101, "C", "T", "1", qual="40", gq="35", dp="18", ad="0,18", af="1.0"),
        ])
        self.assertEqual(merged, 1)
        self.assertEqual(len(records), 1)
        fields = records[0]
        self.assertEqual(fields[1], "100")
        self.assertEqual(fields[3], "AC")
        self.assertEqual(fields[4], "GT")
        self.assertEqual(fields[5], "30")             # QUAL min
        sample = dict(zip(fields[8].split(":"), fields[9].split(":")))
        self.assertEqual(sample["GT"], "1")
        self.assertEqual(sample["GQ"], "30")
        self.assertEqual(sample["DP"], "18")
        self.assertEqual(sample["AD"], "0,18")
        self.assertEqual(sample["AF"], "1")
        self.assertEqual(sample["PL"], ".")
        self.assertIn("MERGED_SNP_POS=100,101", fields[7])

    def test_homozygous_alt_adjacent_snps_are_merged(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "1/1"),
            var_line(101, "C", "T", "1/1"),
        ])
        self.assertEqual(merged, 1)
        self.assertEqual(records[0][3], "AC")
        self.assertEqual(records[0][4], "GT")
        self.assertEqual(records[0][9].split(":")[0], "1/1")

    def test_phased_cis_with_same_ps_is_merged(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "0|1", ps="100"),
            var_line(101, "C", "T", "0|1", ps="100"),
        ])
        self.assertEqual(merged, 1)
        self.assertEqual(records[0][3], "AC")
        sample = dict(zip(records[0][8].split(":"), records[0][9].split(":")))
        self.assertEqual(sample["GT"], "0|1")
        self.assertEqual(sample["PS"], "100")

    def test_phased_trans_is_not_merged(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "0|1", ps="100"),
            var_line(101, "C", "T", "1|0", ps="100"),
        ])
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 2)

    def test_phased_different_ps_is_not_merged(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "0|1", ps="100"),
            var_line(101, "C", "T", "0|1", ps="200"),
        ])
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 2)

    def test_unphased_het_is_not_merged_without_force(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "0/1"),
            var_line(101, "C", "T", "0/1"),
        ])
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 2)

    def test_unphased_het_is_merged_with_force(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "0/1"),
            var_line(101, "C", "T", "0/1"),
        ], force=True)
        self.assertEqual(merged, 1)
        self.assertEqual(records[0][3], "AC")
        self.assertEqual(records[0][9].split(":")[0], "0/1")

    def test_snps_at_the_same_position_are_not_merged(self):
        for force, gt in ((True, "0/1"), (False, "1/1")):
            with self.subTest(force=force, gt=gt):
                merged, records = self.merge([
                    var_line(100, "A", "C", gt),
                    var_line(100, "A", "T", gt),
                ], force=force)
                self.assertEqual(merged, 0)
                self.assertEqual([(r[1], r[3], r[4]) for r in records],
                                 [("100", "A", "C"), ("100", "A", "T")])

    def test_force_requires_the_same_gt(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "0/1"),
            var_line(101, "C", "T", "1/1"),
        ], force=True)
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 2)

    def test_nonzero_max_gap_is_rejected(self):
        # Padding for unchanged bases is not implemented yet; merging with a gap
        # would produce a REF/ALT that does not match the reference span.
        lines = [
            var_line(100, "A", "G", "1"),
            var_line(102, "C", "T", "1"),
        ]
        with self.assertRaises(ValueError):
            self.merge(lines, max_gap=1)

    def test_filter_mismatch_is_not_merged(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "1", filt="PASS"),
            var_line(101, "C", "T", "1", filt="LowQual"),
        ])
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 2)

    def test_indel_between_snps_blocks_merging(self):
        merged, records = self.merge([
            var_line(100, "A", "G", "1"),
            var_line(101, "C", "CA", "1"),   # insertion, not a mergeable SNP
            var_line(102, "G", "T", "1"),
        ])
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 3)

    def test_indel_on_earlier_chromosome_does_not_block_later_ones(self):
        deletion = "\t".join([
            "chr1", "1", ".", "A" * 20, "A", ".", "PASS", ".", "GT", "1/1",
        ]) + "\n"
        merged, records = self.merge([
            deletion,
            var_line(10, "A", "G", "1/1", chrom="chr2"),
            var_line(11, "C", "T", "1/1", chrom="chr2"),
        ])
        self.assertEqual(merged, 1)
        self.assertEqual(len(records), 2)
        self.assertEqual(records[1][0], "chr2")
        self.assertEqual(records[1][3], "AC")
        self.assertEqual(records[1][4], "GT")

    def test_single_snp_is_unchanged(self):
        merged, records = self.merge([var_line(100, "A", "G", "1")])
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0][3], "A")

    def test_multiallelic_snp_is_not_merged(self):
        merged, records = self.merge([
            var_line(100, "A", "G,T", "1/2"),
            var_line(101, "C", "T", "1"),
        ])
        self.assertEqual(merged, 0)
        self.assertEqual(len(records), 2)

    def test_mapping_file_lists_original_snps(self):
        mapping = os.path.join(self.root, "map.tsv")
        self.merge([
            var_line(100, "A", "G", "1"),
            var_line(101, "C", "T", "1"),
        ], mapping=mapping)
        with open(mapping) as handle:
            rows = [line.rstrip("\n").split("\t") for line in handle]
        self.assertEqual(rows[0][0], "#MNP_CHROM")
        self.assertEqual(len(rows), 3)  # header + 2 SNPs
        self.assertEqual([row[6] for row in rows[1:]], ["100", "101"])
        self.assertEqual({row[1] for row in rows[1:]}, {"100"})
        self.assertEqual({row[3] for row in rows[1:]}, {"GT"})

    def test_merged_haplotype_matches_original(self):
        reference = "ACGTA"  # positions 100..104
        original = [
            ["chr1", "100", ".", "A", "G"],
            ["chr1", "101", ".", "C", "T"],
            ["chr1", "102", ".", "G", "A"],
        ]
        merged_records = [
            ["chr1", "100", ".", "ACG", "GTA"],
        ]
        self.assertEqual(
            apply_variants(reference, 100, original),
            apply_variants(reference, 100, merged_records),
        )


if __name__ == "__main__":
    unittest.main()
