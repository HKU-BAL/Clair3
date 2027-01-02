"""Merge runs of adjacent SNPs into MNP (multi-nucleotide polymorphism) records.

Clair3 calls each candidate position independently, so a substitution that spans
several adjacent bases on one haplotype is reported as a run of neighbouring SNPs.
Some databases and callers (ClinVar, DRAGEN, ...) use a single MNP / delins record
instead. This script converts one representation into the other without changing
the underlying haplotype (issue #407).

The conversion is only performed when the merge is unambiguous:

* haploid calls (GT ``1``);
* homozygous-alt calls (GT ``1/1``);
* phased calls that are cis and share the same phase set (``PS``).

Unphased heterozygous calls are ambiguous (cis and trans are indistinguishable),
so they are left untouched unless ``--force_merging_unphased_snps_into_mnp`` is given.
That option still requires
all merged records to carry the same GT string.

The script is a representation-only post-processing step: QUAL, GQ, DP, AD and AF
are conservative upper bounds (minimum over the merged records), and PL is set to
``.`` because per-site genotype likelihoods cannot be combined into an MNP
likelihood. See docs/mnp_representation.md for details.
"""
import argparse
import os
import re
import shlex
import subprocess
import sys

MERGE_INFO_ID = "MERGED_SNP_POS"
SNP_BASES = set("ACGTN")
MAP_HEADER = (
    "#MNP_CHROM\tMNP_POS\tMNP_REF\tMNP_ALT\tMNP_GT\t"
    "SNP_CHROM\tSNP_POS\tSNP_REF\tSNP_ALT\tSNP_QUAL\tSNP_FILTER\n"
)


class Record(object):
    __slots__ = ("chrom", "pos", "rsid", "ref", "alt", "qual", "filt", "info",
                 "fmt", "sample", "raw")

    def __init__(self, fields, raw):
        self.chrom = fields[0]
        self.pos = int(fields[1])
        self.rsid = fields[2]
        self.ref = fields[3]
        self.alt = fields[4]
        self.qual = fields[5]
        self.filt = fields[6]
        self.info = fields[7]
        self.fmt = fields[8].split(":") if len(fields) > 8 else []
        self.sample = fields[9].split(":") if len(fields) > 9 else []
        self.raw = raw

    def end(self):
        """1-based inclusive end of the record (uses END= for symbolic records)."""
        match = re.search(r"(?:^|;)END=(\d+)", self.info)
        if match is not None:
            return int(match.group(1))
        return self.pos + len(self.ref) - 1

    def is_mergeable_snp(self):
        return (
            len(self.ref) == 1
            and len(self.alt) == 1
            and self.ref.upper() in SNP_BASES
            and self.alt.upper() in SNP_BASES
        )

    def gt(self):
        if "GT" not in self.fmt:
            return None
        index = self.fmt.index("GT")
        if index >= len(self.sample):
            return None
        return self.sample[index]

    def value_of(self, key):
        if key not in self.fmt:
            return None
        index = self.fmt.index(key)
        if index >= len(self.sample):
            return None
        return self.sample[index]

    def ps(self):
        value = self.value_of("PS")
        if value is None or value in (".", ""):
            return None
        return value


def genotype_class(record):
    """Return (class, alt_haplotype_index) for a call, or (None, None).

    class is one of "haploid", "hom", "phased", "unphased_het".
    """
    gt = record.gt()
    if gt is None:
        return None, None
    separator = "|" if "|" in gt else ("/" if "/" in gt else None)
    alleles = re.split(r"[|/]", gt)
    if not alleles or any(allele not in ("0", "1") for allele in alleles):
        return None, None
    if len(alleles) == 1:
        return ("haploid", None) if alleles[0] == "1" else (None, None)
    if len(alleles) != 2:
        return None, None
    if alleles[0] == "1" and alleles[1] == "1":
        return "hom", None
    if separator == "|" and set(alleles) == {"0", "1"}:
        return "phased", alleles.index("1")
    return "unphased_het", None


def can_extend(run, record, max_gap, force):
    first = run[0]
    last = run[-1]
    if record.chrom != first.chrom:
        return False
    if record.filt != first.filt:
        return False
    if not record.is_mergeable_snp():
        return False
    if record.pos - last.pos - 1 > max_gap:
        return False

    if force:
        # Even with --force_merging_unphased_snps_into_mnp we refuse to merge calls with different genotypes;
        # a phased trans pair (0|1 vs 1|0) is therefore never merged.
        return record.gt() is not None and record.gt() == first.gt()

    first_class, first_alt_index = genotype_class(first)
    other_class, other_alt_index = genotype_class(record)
    if first_class is None or other_class is None:
        return False
    if first_class != other_class:
        return False
    if first_class == "unphased_het":
        # Cis and trans are indistinguishable without phasing.
        return False
    if first_class == "phased":
        if first_alt_index != other_alt_index:
            return False
        first_ps = first.ps()
        if first_ps is None or first_ps != record.ps():
            return False
    return True


def _is_missing(value):
    return value is None or value == "" or value == "."


def _format_number(value):
    value = float(value)
    if value.is_integer():
        return str(int(value))
    return "%.6g" % value


def _min_numeric(values):
    numbers = []
    for value in values:
        if _is_missing(value):
            return "."
        try:
            numbers.append(float(value))
        except ValueError:
            return "."
    return _format_number(min(numbers))


def _min_ad(values):
    parsed = []
    for value in values:
        if _is_missing(value):
            return "."
        parts = value.split(",")
        if not parts or any(_is_missing(part) for part in parts):
            return "."
        try:
            parsed.append([int(part) for part in parts])
        except ValueError:
            return "."
    if len({len(entry) for entry in parsed}) != 1:
        return "."
    return ",".join(str(min(entry[i] for entry in parsed)) for i in range(len(parsed[0])))


def _common_value(records, key):
    values = [record.value_of(key) for record in records]
    if any(value is None for value in values):
        return "."
    if len(set(values)) != 1:
        return "."
    return values[0]


def _add_info_tag(info, key, value):
    if _is_missing(info):
        return "%s=%s" % (key, value)
    return "%s;%s=%s" % (info.rstrip(";"), key, value)


def merge_records(records):
    """Return the merged VCF line and its merged fields."""
    first = records[0]
    ref = "".join(record.ref for record in records)
    alt = "".join(record.alt for record in records)
    qual = _min_numeric([record.qual for record in records])
    info = _add_info_tag(first.info, MERGE_INFO_ID,
                         ",".join(str(record.pos) for record in records))

    values = []
    for key in first.fmt:
        if key == "GT":
            values.append(first.gt() if first.gt() is not None else ".")
        elif key in ("GQ", "DP", "AF"):
            values.append(_min_numeric([record.value_of(key) for record in records]))
        elif key == "AD":
            values.append(_min_ad([record.value_of(key) for record in records]))
        elif key == "PL":
            values.append(".")
        else:
            values.append(_common_value(records, key))

    line = "\t".join([
        first.chrom,
        str(first.pos),
        ".",
        ref,
        alt,
        qual,
        first.filt,
        info,
        ":".join(first.fmt),
        ":".join(values),
    ])
    return line, ref, alt, values


def iter_vcf_lines(path):
    if path.endswith(".gz"):
        process = subprocess.Popen(
            shlex.split("pigz -fdc -p 2 %s" % shlex.quote(path)),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        try:
            for line in process.stdout:
                yield line
        finally:
            process.stdout.close()
            process.wait()
    else:
        with open(path, "r") as handle:
            for line in handle:
                yield line


def merge_vcf(vcf_fn, output_fn, max_gap=0, min_run=2, force=False, mapping_fn=None):
    """Merge adjacent SNPs in ``vcf_fn`` and write a plain VCF to ``output_fn``.

    Returns (merged_runs, total_records, output_records).
    """
    if max_gap != 0:
        raise ValueError(
            "max_gap > 0 is not supported yet: the merged REF/ALT would omit the "
            "unchanged bases between the SNPs. Only strictly adjacent SNPs can be merged.")
    header = []
    records_written = 0
    merged_runs = 0
    multi_sample = False
    mapping_handle = open(mapping_fn, "w") if mapping_fn else None
    if mapping_handle:
        mapping_handle.write(MAP_HEADER)

    run = []
    blocked_until = 0  # 1-based inclusive end of the last non-SNP record
    current_chrom = None

    with open(output_fn, "w") as out:
        def write_raw(raw):
            out.write(raw if raw.endswith("\n") else raw + "\n")

        def flush_run(merge_allowed=True):
            nonlocal records_written, merged_runs
            if not run:
                return
            if merge_allowed and len(run) >= max(2, min_run):
                line, mnp_ref, mnp_alt, values = merge_records(run)
                out.write(line + "\n")
                records_written += 1
                merged_runs += 1
                if mapping_handle:
                    mnp_gt = values[run[0].fmt.index("GT")] if "GT" in run[0].fmt else "."
                    for record in run:
                        mapping_handle.write("\t".join([
                            run[0].chrom, str(run[0].pos), mnp_ref, mnp_alt, mnp_gt,
                            record.chrom, str(record.pos), record.ref, record.alt,
                            record.qual, record.filt,
                        ]) + "\n")
            else:
                for record in run:
                    write_raw(record.raw)
                    records_written += 1
            del run[:]

        for line in iter_vcf_lines(vcf_fn):
            if line.startswith("##"):
                header.append(line)
                continue
            if line.startswith("#CHROM"):
                header.append(line)
                if len(line.rstrip("\n").split("\t")) > 10:
                    multi_sample = True
                continue
            if line.startswith("#"):
                header.append(line)
                continue
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                # Not a parseable record; keep it untouched.
                flush_run(merge_allowed=False)
                write_raw(line)
                records_written += 1
                continue
            record = Record(fields, line)
            if record.chrom != current_chrom:
                # Positions restart on every chromosome; an indel on an
                # earlier chromosome must not block SNPs here.
                flush_run()
                current_chrom = record.chrom
                blocked_until = 0
            mergeable = record.is_mergeable_snp() and not multi_sample

            if not mergeable:
                # A record at the same position as a pending SNP must not be
                # merged across (the two representations would overlap).
                may_merge = not run or record.pos > run[-1].pos
                flush_run(merge_allowed=may_merge)
                write_raw(line)
                records_written += 1
                blocked_until = max(blocked_until, record.end())
                continue

            if record.pos <= blocked_until:
                # Overlaps an earlier non-SNP record (e.g. a long deletion).
                flush_run()
                write_raw(line)
                records_written += 1
                continue

            if run and can_extend(run, record, max_gap, force):
                if record.pos <= run[-1].pos:
                    # Two SNPs at one position are alternative alleles, not
                    # neighbours. Which of them belongs to the run is unknown.
                    flush_run(merge_allowed=False)
                    write_raw(line)
                    records_written += 1
                    blocked_until = max(blocked_until, record.pos)
                    continue
                run.append(record)
            else:
                flush_run()
                run.append(record)

        flush_run()

    if multi_sample:
        print("[WARNING] Multi-sample VCF detected; records are passed through unchanged.",
              file=sys.stderr)

    if mapping_handle:
        mapping_handle.close()

    # Header is written after the body above; rewrite the file with the header
    # first. This keeps the streaming loop simple and the files are line based.
    _prepend_header(output_fn, header)
    return merged_runs, records_written


def _prepend_header(path, header):
    if not header:
        return
    tmp_path = path + ".header.tmp"
    info_line = (
        "##INFO=<ID=%s,Number=.,Type=String,Description=\"1-based positions of "
        "adjacent SNPs merged into this MNP record by MergeAdjacentSNPsAsMNP\">\n"
        % MERGE_INFO_ID
    )
    has_info_definition = any(line.startswith("##INFO=<ID=%s," % MERGE_INFO_ID)
                              for line in header)
    with open(tmp_path, "w") as out:
        for line in header:
            if line.startswith("#CHROM") and not has_info_definition:
                out.write(info_line)
            out.write(line)
        with open(path, "r") as body:
            for line in body:
                out.write(line)
    os.replace(tmp_path, path)


def compress_index_vcf(path):
    plain_path = path[:-3] if path.endswith(".gz") else path
    gz_path = plain_path + ".gz"
    for command in ("bgzip -f %s" % shlex.quote(plain_path),
                    "tabix -f -p vcf %s" % shlex.quote(gz_path)):
        completed = subprocess.run(shlex.split(command), stdout=subprocess.PIPE,
                                   stderr=subprocess.PIPE, universal_newlines=True)
        if completed.returncode != 0:
            sys.exit("[ERROR] %s failed: %s" % (command, completed.stderr.strip()))


def main():
    parser = argparse.ArgumentParser(
        description="Merge runs of adjacent SNPs into MNP records (issue #407)")
    parser.add_argument("--vcf_fn", type=str, required=True,
                        help="Input VCF (.vcf or .vcf.gz)")
    parser.add_argument("--output_fn", type=str, required=True,
                        help="Output VCF path; a .gz suffix is added if missing")
    parser.add_argument("--max_gap", type=int, default=0, help=argparse.SUPPRESS)
    parser.add_argument("--min_snps_in_run", dest="min_run", type=int, default=2,
                        help=("Only merge runs with at least this many SNPs (default 2; "
                              "raise it to leave shorter runs unmerged)"))
    parser.add_argument("--force_merging_unphased_snps_into_mnp", dest="force",
                        action="store_true",
                        help="Also merge unphased/ambiguous calls (same GT required)")
    parser.add_argument("--mapping_fn", type=str, default=None,
                        help="Optional TSV mapping from merged MNP back to its SNPs")
    args = parser.parse_args()

    if args.max_gap != 0:
        sys.exit("[ERROR] --max_gap > 0 is not supported yet; only strictly adjacent "
                 "SNPs can be merged")
    if args.min_run < 2:
        sys.exit("[ERROR] --min_snps_in_run must be >= 2")

    plain_output = args.output_fn[:-3] if args.output_fn.endswith(".gz") else args.output_fn
    merged_runs, records_written = merge_vcf(
        args.vcf_fn, plain_output, args.max_gap, args.min_run, args.force, args.mapping_fn)
    compress_index_vcf(args.output_fn)
    print("[INFO] Merged %d run(s); wrote %d record(s) to %s.gz" %
          (merged_runs, records_written, plain_output))


if __name__ == "__main__":
    main()
