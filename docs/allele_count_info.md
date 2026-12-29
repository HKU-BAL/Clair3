# Per-strand allele count INFO fields

Clair3 reports eight per-strand A/C/G/T base counts in the VCF `INFO` column:

| INFO field | Meaning |
| --- | --- |
| `FAU` | count of A on the forward strand |
| `FCU` | count of C on the forward strand |
| `FGU` | count of G on the forward strand |
| `FTU` | count of T on the forward strand |
| `RAU` | count of A on the reverse strand |
| `RCU` | count of C on the reverse strand |
| `RGU` | count of G on the reverse strand |
| `RTU` | count of T on the reverse strand |

All fields are `Number=1, Type=Integer` and appear in the header. The names and
forward/reverse split follow the ClairS/ClairS-TO convention (Clair3 describes the input BAM,
not a tumor/normal pair).

These fields are purely observational: they do **not** change any calling decision, genotype,
quality score, `FILTER`, `DP`, `AD`, or `AF`. They exist so downstream tools and users can inspect
the raw base composition at a record, for example to filter calls or re-examine `RefCall`
records that have apparent alternative-allele support. A `RefCall` with a non-zero
alternative base count in these fields simply shows the observed reads; Clair3's genotype or
filter decision is unchanged.

## What is counted

- **Position:** the VCF `POS` (1-based). For an insertion or deletion record, these are the
  A/C/G/T bases observed at the `POS` anchor base, **not** the number of indel-supporting reads
  split by strand.
- **Reads:** the reads Clair3 used at that position after its normal read filters (the same
  filtered read set underlying `DP`/`AD` in that record: primary alignments passing
  Clair3's flags, mapping-quality threshold `--min_mq` (default 5), and base-quality threshold
  `--min_BQ` (default 0)). `P` (pileup) and `F` (full-alignment) records each use the read set
  of their own calling path.
- **Strand:** the read's alignment strand (`FLAG & 16`): forward = not set, reverse = set.
  This is not inferred from the reference direction.
- **Bases:** only unambiguous `A`, `C`, `G`, `T` bases are counted. Reads with a deletion/gap
  spanning the position, and ambiguous bases such as `N`, are not included in the eight fields.
- **Multi-allelic records:** counts are always per base (A/C/G/T), not per ALT allele. For
  `ALT=T,AT` the fields still report the four base counts at `POS`; map `ALT` bases yourself.
- **Records that carry the fields:**
  - every emitted candidate record: `PASS`, `LowQual`, `RefCall`, and both `P` and `F` records;
  - in `--print_ref_calls` output, `RefCall` rows in the final `merge_output.vcf.gz` also carry them;
  - in `--gvcf` output, variant records (including records whose `ALT` contains `<NON_REF>`)
    carry them; pure reference block records (`ALT=<NON_REF>` with `END=`) do not, because they
    have no candidate `alt_info`.
- **Different calling paths:** for the same candidate position, `P` and `F` paths produce
  their own counts from their own read set (they can differ if the paths use different reads).

## Relationship to `DP`, `AD`, and `AF`

The sum `FAU+FCU+FGU+FTU+RAU+RCU+RGU+RTU` is the number of A/C/G/T base observations at the
position. It is **not** guaranteed to equal `DP` or the sum of `AD`:

- **`DP` and deletions/gaps/N:** `DP` can be larger than the tag sum because `DP` also counts
  reads with a deletion/gap covering the position (and ambiguous `N` bases), which are not
  A/C/G/T bases. This is common at indel positions and in regions with many local deletions
  (in a chr22 ONT run, about 17% of records had `sum(tags) != DP`, almost all with `DP` larger).
- **`AD` reference value and indels at the same site:** Clair3's internal reference count used
  for `AD` subtracts reads that support an insertion or deletion at the same position, whereas
  these tags count the actual anchor base carried by all reads, including indel-supporting reads.
  Thus the reference-base tag can be larger than `AD`'s reference value (often by a few reads)
  at sites with co-occurring indel support. For biallelic SNP records in the chr22 test, the
  `AD` ALT value matched the corresponding ALT base tag in all 72,774 records.
- **Rare `sum(tags) > DP` in full-alignment deletion candidates:** for deletion candidates the
  full-alignment path excludes reads clipped just after the breakpoint from `DP`/`AD` (its
  `clipped_ref` adjustment), but the tags are raw base observations and still count those reads.
  On chr22 this affected 47 of 92,515 merged records (0.05%, at most 74 reads at a very
  high-depth site); pileup records never exceeded `DP`.
- **`AF`** is Clair3's observed allele frequency field computed from its internal allele counts
  (for a `RefCall`, `AF` is the reference-allele fraction); it is not derived from these eight
  fields.

## Examples

A PASS SNP record (chr22 ONT example):

```text
chr22  30000353  .  G  T  31.77  PASS  P;FAU=0;FCU=1;FGU=0;FTU=12;RAU=0;RCU=0;RGU=0;RTU=21  GT:GQ:DP:AD:AF  1/1:31:34:0,33:0.9706
```

Here T is observed 12 + 21 = 33 times (matching `AD` ALT = 33), A is observed 0, G is observed 0,
and C is observed once on the forward strand (`FCU=1`): 34 A/C/G/T observations in total, equal
to `DP`. The extra C read is visible in the tags even though `AD` only lists the chosen REF/ALT
alleles.

A `RefCall` with apparent alternative support (illustrative):

```text
chr20  9201  .  T  .  6.16  RefCall  P;FAU=15;FCU=0;FGU=0;FTU=17;RAU=0;RCU=0;RGU=0;RTU=0  GT:GQ:DP:AD:AF  0/0:6:32:17:0.5312
```

`T` (the reference base) is observed 17 times and `A` 15 times (`DP=32`); the `RefCall` decision
is unchanged, and the tags let a downstream user see that 15 of 32 reads carry A.

An insertion record (illustrative; `POS` anchor base is T):

```text
chr20  9000  .  T  TTT  39.37  PASS  F;FAU=0;FCU=0;FGU=0;FTU=29;RAU=0;RCU=0;RGU=0;RTU=31  GT:GQ:DP:AD:AF  0/1:39:60:28,32:0.5333
```

Here `FTU+RTU = 60` is the count of reads whose base at the anchor `POS` is T (both the 28
reference-supporting and the 32 insertion-supporting reads carry T at the anchor); it is not the
strand split of the 32 insertion reads (`AD` ALT = 32). The same anchor convention applies to a
deletion such as `chr20 7000 ACCTA>A`: the A/C/G/T tags count bases at position 7000, including
deletion-supporting reads that still carry the anchor A.

## Using the fields downstream

With `bcftools` (the fields are declared in the VCF header):

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/FAU\t%INFO/FCU\t%INFO/FGU\t%INFO/FTU\t%INFO/RAU\t%INFO/RCU\t%INFO/RGU\t%INFO/RTU\n' \
  merge_output.vcf.gz
```

Typical uses are:

- **Inspecting or filtering RefCalls:** compute the fraction of non-reference base observations
  from the tags (e.g. `sum(tags) - tag(REF)` for a single-base `REF`) and filter or flag records
  above a user-chosen threshold yourself. This is post-hoc user filtering; Clair3's calling and
  `FILTER` column are unchanged.
- **Checking strand balance:** compare forward and reverse counts for the same base, e.g. for
  heuristics about strand-biased artifacts. The counts are raw observations; no strand-bias filter
  is applied by Clair3.

Because the counts are not a replacement for Clair3's genotype likelihoods, `QUAL`, or `GQ`, use
them as complementary evidence alongside those fields.

## Validation summary

- We have tested: Synthetic short-read (Illumina path) and long-read (ONT C path) tests covering SNPs, a
  heterozygous deletion, heterozygous insertion, multi-allelic records, `RefCall` rows,
  `--print_ref_calls`, and `--gvcf`; C and Python paths produced identical tags on the same ONT
  BAM.
- HG002 chr22 ONT test (~43x, 92,515 merged records; 245,583 pileup and 77,735
  full-alignment records): baseline vs patched VCFs were identical in every column except `INFO`
  (which is the baseline `INFO` plus the eight new tags); all records carry the eight integer fields;
  random samples of 200 records per VCF matched independent `pysam` base counts on the CRAM
  exactly (600/600).

## Removing the fields from an existing VCF

  The eight fields are additive and follow the VCF specification, so standard downstream tools can ignore them without any change.  If a downstream workflow really needs to remove all eight annotations (both the values and their header lines) from an existing VCF, they can be simply removed with `bcftools annotate`:

  ```bash
  bcftools annotate \
    -x INFO/FAU,INFO/FCU,INFO/FGU,INFO/FTU,INFO/RAU,INFO/RCU,INFO/RGU,INFO/RTU \
    -Oz -o merge_output.no_allele_counts.vcf.gz \
    --write-index \
    merge_output.vcf.gz
  ```
  --write-index requires bcftools >= 1.11; with older versions, run
  tabix -p vcf merge_output.no_allele_counts.vcf.gz afterwards instead. The P/F flags and all
  FORMAT fields are unchanged, so the resulting VCF has the same INFO layout as before these
  fields were added. The same command works for the pileup, full-alignment, and GVCF outputs.
