"""Regression tests for AddPairEndAlleleDepth."""
import unittest

from postprocess.AddPairEndAlleleDepth import update_header


class UpdateHeaderTest(unittest.TestCase):
    def test_meta_information_lines_are_closed(self):
        header = (
            "##fileformat=VCFv4.2\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        )
        lines = update_header(header).splitlines()
        pead = [line for line in lines if line.startswith("##FORMAT=<ID=PEAD,")]
        self.assertEqual(len(pead), 1)
        self.assertTrue(pead[0].endswith("\">"))
        self.assertTrue(lines[-1].startswith("#CHROM"))


if __name__ == "__main__":
    unittest.main()
