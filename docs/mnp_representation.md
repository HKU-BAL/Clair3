# MNP representation: merging adjacent SNVs

Clair3 calls each candidate position independently, so a substitution that changes several
adjacent bases on one haplotype is reported as a run of neighbouring SNVs. Databases and
haplotype-based callers (ClinVar, DRAGEN, GATK HaplotypeCaller, ...) often use a single
**MNP** (multi-nucleotide polymorphism) or **delins** record instead. The two representations
describe the same haplotype and VCF allows both.

`postprocess/MergeAdjacentSNVsAsMNP.py` converts Clair3's primitive representation into the
compact one, as an **optional, representation-only** post-processing step.

Example (chr15:43600609–43600610, `GT` → `AG`):

```
# before
chr15  43600609  .  G   A   ...
chr15  43600610  .  T   G   ...

# after
chr15  43600609  .  GT  AG  ...   INFO=...;MERGED_SNV_POS=43600609,43600610
```

The resulting haplotype is unchanged; only the way it is split into VCF records changes.

## When merging is performed

A run of SNVs is merged only when the cis/trans ambiguity is resolved:

| Call | Merged |
|---|---|
| haploid (`GT=1`) | yes |
| homozygous alt (`GT=1/1`) | yes |
| phased and cis, same `PS` (`0|1`…`0|1` or `1|0`…`1|0`) | yes |
| phased trans (`0|1` … `1|0`) | no |
| different phase sets | no |
| unphased heterozygous (`0/1`) | no, unless `--force` |
| different genotypes in the run | no (even with `--force`) |
| a deletion/insertion or another overlapping record in between | no |
| different `FILTER` values | no |

Records are merged only when they are **strictly adjacent** by default (`--max_gap 0`); use
`--max_gap N` to tolerate up to `N` unchanged bases between them.

`--force` additionally merges unphased heterozygous calls (it asserts that they are cis); the
merged record keeps the shared GT string. Use it only when you know the calls are on the same
haplotype — the VCF haplotype itself is identical, but a trans pair would be misrepresented.

## Usage

```bash
python3 ${CLAIR3_PATH}/clair3.py MergeAdjacentSNVsAsMNP \
  --vcf_fn merge_output.vcf.gz \
  --output_fn merge_output.mnp.vcf \
  [--max_gap 0] \
  [--min_run 2] \
  [--force] \
  [--mapping_fn merge_output.mnp.tsv]
```

The output is written to `--output_fn` and compressed/indexed with `bgzip`/`tabix`
(`merge_output.mnp.vcf.gz` and `.tbi`). Clair3's default VCF output does not go through this
step; it is opt-in.

## Field semantics

Per-site values cannot be combined into an MNP likelihood without re-genotyping, so the merged
record uses conservative values:

| Field | Value |
|---|---|
| `REF`/`ALT` | concatenation of the merged SNVs |
| `POS` | position of the first SNV |
| `GT` | the shared genotype (`1`, `1/1`, `0\|1`, ...) |
| `QUAL`, `GQ`, `DP` | minimum over the merged records |
| `AD` | per-allele minimum |
| `AF` | minimum allele frequency |
| `PL` | `.` (per-site likelihoods cannot be combined) |
| `PS`/`HP` | kept when consistent, otherwise `.` |
| `FILTER` | unchanged (all records must share it) |
| `INFO` | first record's INFO plus `MERGED_SNV_POS` |

`DP` and `AD` are upper bounds for the full-span support (reads covering only part of the MNP
are not distinguished by per-site counts). If you need exact values for the merged allele,
re-genotype from the BAM after merging.

## Mapping file

With `--mapping_fn`, a TSV maps each merged MNP back to the original SNVs (one row per SNV):

```
#MNP_CHROM  MNP_POS   MNP_REF  MNP_ALT  MNP_GT  SNV_CHROM  SNV_POS   SNV_REF  SNV_ALT  SNV_QUAL  SNV_FILTER
chr15       43600609  GT       AG       1       chr15      43600609  G        A        32.94     PASS
chr15       43600609  GT       AG       1       chr15      43600610  T        G        110       PASS
```

## Notes

- The script assumes a single-sample VCF (Clair3's output). Multi-sample VCFs are passed through
  unchanged with a warning.
- This is a representation change, not a re-genotyping step. When comparing against ClinVar or
  another caller, representation-aware tools (`vcfdist`, `hap.py`, `rtg vcfeval`) remain the
  robust choice; merging helps when the downstream tool matches records literally.
- The script uses only the standard library plus `pigz`/`bgzip`/`tabix` (already required by
  Clair3).
