"""Regression tests for SwitchZygosityBasedOnSVCalls."""
import argparse
import concurrent.futures
import os
import tempfile
import unittest
from unittest import mock

from postprocess import SwitchZygosityBasedOnSVCalls as switch

VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
    "chr1\t100\t.\tA\tG\t30\tPASS\tF\tGT:GQ:AF\t1/1:30:0.6\n"
    "chr1\t200\t.\tC\tT\t25\tPASS\tF\tGT:GQ:AF\t0/1:25:0.5\n"
)


class FakeProcess(object):
    """Stand-in for pigz, which may not be installed where the tests run."""

    def __init__(self, command):
        self.stdout = open(command[-1])


class SwitchZygosityTest(unittest.TestCase):
    def test_variant_is_kept_without_sv_qual(self):
        with tempfile.TemporaryDirectory() as root:
            vcf_input = os.path.join(root, "input.vcf").replace(os.sep, "/")
            vcf_output = os.path.join(root, "output.vcf")
            with open(vcf_input, "w") as handle:
                handle.write(VCF)

            args = argparse.Namespace(
                ctg_name=None, threads=1, clair3_vcf_input=vcf_input,
                vcf_output=vcf_output, sv_vcf_input=None, sv_bed_input=None,
                use_sv_qual=True, filter_tag=None, sv_filter_tag="PASS",
                sv_alt_tag="<DEL>", max_af_for_zygosity_switching=0.7)
            with mock.patch.object(switch, "subprocess_popen", FakeProcess), \
                    mock.patch.object(switch, "compress_index_vcf"), \
                    mock.patch.object(switch, "extract_base",
                                      lambda v: (False, (v.ctg_name, v.pos))), \
                    mock.patch.object(concurrent.futures, "ProcessPoolExecutor",
                                      concurrent.futures.ThreadPoolExecutor):
                switch.Run(args)

            with open(vcf_output) as handle:
                rows = [line.rstrip("\n").split("\t") for line in handle
                        if not line.startswith("#")]

        self.assertEqual([row[1] for row in rows], ["100", "200"])
        # The genotype is switched, the QUAL stays the one of Clair3.
        self.assertEqual(rows[0][5], "30")
        self.assertEqual(rows[0][9], "0/1:30:0.6")


if __name__ == "__main__":
    unittest.main()
