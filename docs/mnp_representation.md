# MNP representation: merging adjacent SNPs

Clair3 calls each candidate position independently, so a substitution that changes several
adjacent bases on one haplotype is reported as a run of neighbouring SNPs. Databases and
haplotype-based callers (ClinVar, DRAGEN, GATK HaplotypeCaller, ...) often use a single
**MNP** (multi-nucleotide polymorphism) or **delins** record instead. The two representations
describe the same haplotype and VCF allows both.

`postprocess/MergeAdjacentSNPsAsMNP.py` converts Clair3's primitive representation into the
compact one, as an **optional, representation-only** post-processing step.

Example (chr15:43600609–43600610, `GT` → `AG`):

```
# before
chr15  43600609  .  G   A   ...
chr15  43600610  .  T   G   ...

# after
chr15  43600609  .  GT  AG  ...   INFO=...;MERGED_SNP_POS=43600609,43600610
```

The resulting haplotype is unchanged; only the way it is split into VCF records changes.

## Quick start

Run it as part of Clair3:

```bash
run_clair3.sh \
  --bam_fn ... --ref_fn ... --model_path ... --output ... \
  --enable_phasing \
  --merge_adjacent_snps_into_mnp
```

`--enable_phasing` is recommended. It runs final-output phasing (WhatsHap) and writes the final VCF
with phased genotypes (`0|1`/`1|0`) and phase sets (`PS`). The merge step only combines calls when
the cis/trans orientation is known: without phasing, heterozygous adjacent SNPs are written as
`0/1`, so the tool cannot tell whether they lie on the same haplotype (cis, mergeable) or on
different haplotypes (trans, must stay separate), and leaves them unmerged — only homozygous-alt
runs are merged. With phasing, phased cis runs that share a `PS` can be merged safely. On HG003
this raised the safe merge count from 23,063 (unphased) to 57,833 (phased). `--haploid_sensitive`
is only for haploid samples and is not required for this step; both options are off by default.

This rewrites `merge_output.vcf.gz` into the MNP representation, keeps the original as
`merge_output.before_merging_snps_into_mnp.vcf.gz`, and writes `merge_output.mnp_list.tsv`. To convert an existing VCF instead,
use the standalone script:

```bash
python3 ${CLAIR3_PATH}/clair3.py MergeAdjacentSNPsAsMNP \
  --vcf_fn merge_output.before_merging_snps_into_mnp.vcf.gz \
  --output_fn merge_output.mnp.vcf
```

## When merging is performed

A **run** is a maximal set of mergeable SNPs on one chromosome that are strictly adjacent and
share the same genotype class and `FILTER` (and `PS` for phased calls). Runs shorter than
`--min_snps_in_run` (default 2) are left as individual SNPs.

A run of SNPs is merged only when the cis/trans ambiguity is resolved:

| Call | Merged |
|---|---|
| haploid (`GT=1`) | yes |
| homozygous alt (`GT=1/1`) | yes |
| phased and cis, same `PS` (`0|1`…`0|1` or `1|0`…`1|0`) | yes |
| phased trans (`0|1` … `1|0`) | no |
| different phase sets | no |
| unphased heterozygous (`0/1`) | no, unless `--force_merging_unphased_snps_into_mnp` |
| different genotypes in the run | no (even with `--force_merging_unphased_snps_into_mnp`) |
| a deletion/insertion or another overlapping record in between | no |
| different `FILTER` values | no |

Only **strictly adjacent** SNPs are merged. A padding mode for SNPs separated by unchanged bases
is not yet available; it will be added in a future release.

`--force_merging_unphased_snps_into_mnp` additionally merges unphased
heterozygous calls (it asserts that they are cis); the merged record keeps the shared GT string.
Use it only when you know the calls are on the same haplotype. For example, if two adjacent
heterozygous SNPs are in trans (`0|1` at one and `1|0` at the other), the flag would merge them
into a single MNP and lose the trans configuration; the resulting record would no longer
represent the two chromosomes correctly.

## Usage

Basic invocation:

```bash
python3 ${CLAIR3_PATH}/clair3.py MergeAdjacentSNPsAsMNP \
  --vcf_fn merge_output.vcf.gz \
  --output_fn merge_output.mnp.vcf
```

Optional arguments:

| Option | Meaning |
|---|---|
| `--min_snps_in_run N` | Only merge runs containing at least `N` SNPs (default 2; set to 3 or more to leave 2-SNP runs unmerged). |
| `--force_merging_unphased_snps_into_mnp` | Also merge unphased heterozygous calls (asserts they are cis; the same GT string is still required). |
| `--mapping_fn FILE` | Write a TSV mapping each MNP back to its original SNPs. |

The output is written to `--output_fn` and compressed/indexed with `bgzip`/`tabix`
(`merge_output.mnp.vcf.gz` and `.tbi`). Clair3's default VCF output does not go through this
step; it is opt-in.

**Note:** the standalone script and `run_clair3` share the SNP/MNP terminology but expose
different option sets because they are different interfaces:

- standalone: `--min_snps_in_run`, `--force_merging_unphased_snps_into_mnp`, and
  `--mapping_fn` (mapping file optional);
- `run_clair3`: `--merge_adjacent_snps_into_mnp` and
  `--force_merging_unphased_snps_into_mnp` (mapping always written; `--min_snps_in_run`
  fixed at 2).

### Running it as part of Clair3

Pass `--merge_adjacent_snps_into_mnp` to `run_clair3.py`/`run_clair3.sh` to run the step
automatically after the pipeline finishes. Final-output phasing (`--enable_phasing`) is
recommended: it writes phased genotypes and `PS`, so the merge step can combine phased cis
heterozygous runs. Without it, heterozygous SNPs remain `0/1`, cis/trans cannot be distinguished,
and only homozygous-alt runs are merged:

```bash
run_clair3.sh \
  --bam_fn ... --ref_fn ... --model_path ... --output ... \
  --enable_phasing \
  --merge_adjacent_snps_into_mnp
```

When enabled:

- `merge_output.vcf.gz` becomes the merged (MNP) representation (with `--pileup_only`,
  `pileup.vcf.gz` is used instead);
- if phasing produced `phased_merge_output.vcf.gz`, that file is rewritten the same way — its
  phase sets are what allow safe cis merging;
- the original VCF is kept as `merge_output.before_merging_snps_into_mnp.vcf.gz` (or `pileup.before_merging_snps_into_mnp.vcf.gz`,
  `phased_merge_output.before_merging_snps_into_mnp.vcf.gz`) and `.tbi`;
- the SNP-to-MNP mapping is written to `merge_output.mnp_list.tsv` (or `pileup.mnp_list.tsv`,
  `phased_merge_output.mnp_list.tsv`);
- the gVCF output (`merge_output.gvcf.gz`) is **not** modified.

When phasing is enabled, the pipeline writes both `merge_output.vcf.gz` (unphased final) and
`phased_merge_output.vcf.gz` (phased final); both are rewritten. Use
`phased_merge_output.vcf.gz` for phasing-aware downstream, and `merge_output.vcf.gz` otherwise.
With `--pileup_only`, the same applies to `pileup.vcf.gz`,
`pileup.before_merging_snps_into_mnp.vcf.gz` and `pileup.mnp_list.tsv`.

Optional companion: `--force_merging_unphased_snps_into_mnp` (default off).

### Choosing the VCF for downstream use

The merged VCF is **not** "MNP-only": unmerged loci are still written as ordinary SNPs/indels.
The difference is that **merged loci no longer have per-SNP records**.

| Downstream task | Use | Why |
|---|---|---|
| Per-SNP matching/annotation (ClinVar SNP entries, gnomAD, legacy tools) | original (`merge_output.before_merging_snps_into_mnp.vcf.gz`) | merged loci have no per-SNP records |
| QC / IGV / per-base review | original | per-base view |
| ClinVar delins/MNP matching, HGVS, joint codon consequence | merged (`merge_output.vcf.gz`) | event-level record |
| DRAGEN / haplotype-caller comparison | merged | compact MNP/delins representation |
| Both views needed | keep both + `merge_output.mnp_list.tsv` | mapping links MNP back to SNPs |

In the HG003 validation, merging added 37 ClinVar MNP matches. It also removed 689 per-SNP
ClinVar IDs, because those SNP records were merged into MNPs — the variants remain in the MNP
records; only the per-SNP records and their IDs disappear. Of the 689 IDs, 62 were at 31 loci that
gained an MNP ID instead; the other 627 had no MNP counterpart. All 689 were benign/likely benign
(569), unclassified/not provided (116), VUS (3) or conflicting (1); none were pathogenic or likely
pathogenic. HG003 is a healthy sample, so a patient sample could still have a pathogenic per-SNP
ID at a merged locus; the original VCF and the mapping file make per-SNP annotation recoverable.

Both this step and final-output phasing are **off by default**. The recommended combination for
clinical/database matching is:

```bash
run_clair3.sh \
  --bam_fn ... --ref_fn ... --model_path ... --output ... \
  --enable_phasing \
  --merge_adjacent_snps_into_mnp
```

To merge heterozygous runs safely, enable final-output phasing as well
(`--enable_phasing`, or `--use_whatshap_for_final_output_phasing`); otherwise the final VCF is
unphased and only homozygous-alt runs are merged.

## Checking MNP alleles against HPRC2

HPRC2 (Human Pangenome Reference Consortium release 2) provides a graph-derived pangenome
catalog. The pantree VCF contains SNP/DEL/INS/REP/**MNP** classes for 233 samples:

- HPRC2 data release: https://humanpangenome.org/hprc-data-release-2/
- pantree VCF: https://zenodo.org/records/15374896
- pantree tool: https://github.com/oclb/pantree

**HG003 is not an HPRC2 sample.** The comparison below is therefore an **allele-presence**
check in the 233-sample cohort, not a sample-level truth evaluation.

For each HG003 MNP (Clair3 v2.0.6), we asked whether the exact allele
`(CHROM, POS, REF, ALT)` occurs in the HPRC2 `VT=MNP` set:

| HG003 VCF | MNPs | exact in HPRC2 MNP | split into SNPs | partial member SNPs | no HPRC2 support |
|---|---|---|---|---|---|
| v2.0.6 | 54,709 | 27,084 (49.5%) | 400 | 7,616 | 19,609 |

- “No HPRC2 support” does **not** mean false positive. Many unmatched MNPs are supported by
  GIAB HG003 truth (4,841 with all member SNPs supported) or lie outside the benchmark BED
  (22,158). Only **461 (~0.84%)** are BED-in, GIAB-unsupported potential false positives.
- The SNPs that get merged are enriched in difficult regions (38.8% in segmental duplications
  or simple repeats vs 15.5% for unmerged SNPs) and have lower assessed precision (97.3% vs
  99.9%), but their recall at merged positions remains high (98.6%).
- Allele presence is not correctness; absence from a 233-sample catalog is not evidence of a
  false positive.
- HPRC2 is a graph-derived catalog; the same locus may be represented as a different variant
  type (SNP/INDEL/REP), and off-reference records (`REF=.`) are excluded.
- Matching is exact at the record level; representation-aware tools (`vcfdist`, `hap.py`,
  `vcfeval`) remain the right choice for accuracy evaluation.

## Field semantics

Per-site values cannot be combined into an MNP likelihood without re-genotyping, so the merged
record uses conservative values:

| Field | Value |
|---|---|
| `REF`/`ALT` | concatenation of the merged SNPs |
| `POS` | position of the first SNP |
| `GT` | the shared genotype (`1`, `1/1`, `0\|1`, ...) |
| `QUAL`, `GQ`, `DP` | minimum over the merged records |
| `AD` | per-allele minimum |
| `AF` | minimum allele frequency |
| `PL` | `.` (per-site likelihoods cannot be combined) |
| `PS`/`HP` | kept when consistent, otherwise `.` |
| `FILTER` | unchanged (all records must share it) |
| `INFO` | first record's INFO plus `MERGED_SNP_POS` |

`DP` and `AD` are upper bounds for the full-span support (reads covering only part of the MNP
are not distinguished by per-site counts). If you need exact values for the merged allele,
re-genotype from the BAM after merging.

For example, if two SNPs have `QUAL` 50 and 30, the merged record gets `QUAL` 30. `PL` is set to
`.` because each `PL` triple is a per-site likelihood; combining them into a joint MNP likelihood
would require re-genotyping the full allele.

## Mapping file

With `--mapping_fn`, a TSV maps each merged MNP back to the original SNPs (one row per SNP):

```
#MNP_CHROM  MNP_POS   MNP_REF  MNP_ALT  MNP_GT  SNP_CHROM  SNP_POS   SNP_REF  SNP_ALT  SNP_QUAL  SNP_FILTER
chr15       43600609  GT       AG       1       chr15      43600609  G        A        32.94     PASS
chr15       43600609  GT       AG       1       chr15      43600610  T        G        110       PASS
```

| Column | Meaning |
|---|---|
| `MNP_CHROM`, `MNP_POS`, `MNP_REF`, `MNP_ALT`, `MNP_GT` | coordinates and genotype of the merged MNP |
| `SNP_CHROM`, `SNP_POS`, `SNP_REF`, `SNP_ALT` | the original SNP |
| `SNP_QUAL`, `SNP_FILTER` | original per-SNP values |

There is one row per original SNP, so the MNP columns repeat. Use this file to project per-SNP
annotations onto the MNP or to split it back into SNPs.

## Notes

- The script assumes a single-sample VCF (Clair3's output). Multi-sample VCFs are passed through
  unchanged with a warning.
- This is a representation change, not a re-genotyping step. When comparing against ClinVar or
  another caller, representation-aware tools (`vcfdist`, `hap.py`, `rtg vcfeval`) remain the
  robust choice; merging helps when the downstream tool matches records literally.
- The script uses only the standard library plus `pigz`/`bgzip`/`tabix` (already required by
  Clair3).
