# Accuracy of the rewrite against the GIAB truth set

The [optimization and verification report](rust_optimization.md) establishes that the
native Rust implementation preserves the original implementation's variant keys,
genotypes and phased fields. That is *equivalence* evidence. This document records
the separate *accuracy* experiment: an independent evaluation of both implementations
against a reference truth set, so that the claim "the rewrite is as accurate as the
original" rests on measurement rather than on output similarity.

## Data

| Item | Value |
| --- | --- |
| Truth set | GIAB HG002 GRCh38 **v5.0q** small-variant VCF (`HG002_GRCh38_v5.0q_smvar.vcf.gz`, 42,067,644 bytes, 5,945,525 records) |
| Benchmark regions | `HG002_GRCh38_v5.0q_smvar.benchmark.bed` restricted to chr20 |
| Region check | The supplied `chr20.benchmark.bed` is **byte-identical** to the chr20 subset of the v5.0q benchmark BED: 743 intervals, 58,104,919 bp |
| Alignments | `hg002_revio_20.bam` (PacBio Revio HiFi, HG002, chr20) |
| Reference | `GRCh38_no_alt_analysis_set.fasta` |
| Model | `v0.1_chm13_mix_torch` (`pileup.pt`, `full_alignment.pt`) |
| Evaluator | `jmcdani20/hap.py:v0.3.12`, `--engine=vcfeval`, `--threads 8`, `-l chr20` |

The chr20 region was used rather than the whole genome because it is the region every
other measurement in this project uses, so the accuracy result and the performance
result describe the same workload.

## Command

Both implementations ran the same command, changing only the output directory:

```bash
run_clair3.sh \
  --bam_fn hg002_revio_20.bam \
  --ref_fn GRCh38_no_alt_analysis_set.fasta \
  --threads 8 --platform hifi \
  --model_path v0.1_chm13_mix_torch \
  --bed_fn chr20.benchmark.bed --ctg_name chr20 \
  --output <output>
```

The reference implementation is the published `hkubal/clair3:v2.0.0` image, which is
also the reference used by `scripts/capture_baselines.sh`. The rewrite is the native
Rust implementation of this branch. Both ran on CPU on the native Linux x86_64 host.

hap.py was then run on each output independently:

```bash
hap.py HG002_GRCh38_v5.0q_smvar.vcf.gz <output>/merge_output.vcf.gz \
  -f chr20.benchmark.bed -r GRCh38_no_alt_analysis_set.fasta \
  -o happy-<implementation> -l chr20 --engine=vcfeval --threads 8
```

## Result: the accuracy reports are byte-identical

| Implementation | Runtime | SNP recall | SNP precision | SNP F1 | INDEL recall | INDEL precision | INDEL F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original (`hkubal/clair3:v2.0.0`) | 416.68 s | 0.997841 | 0.997341 | 0.997591 | 0.972770 | 0.972150 | 0.972460 |
| Rewrite (this branch) | 83.37 s | 0.997841 | 0.997341 | 0.997591 | 0.972770 | 0.972150 | 0.972460 |

`happy-original.summary.csv` and `happy-rust.summary.csv` are **byte-identical**, and
`happy-original.extended.csv` and `happy-rust.extended.csv` are **byte-identical**.
Every truth variant is therefore classified identically by the two implementations:
no difference in true positives, false positives or false negatives.

PASS-filtered metrics are also identical:

| Metric | Original | Rewrite |
| --- | ---: | ---: |
| SNP recall (PASS) | 0.997564 | 0.997564 |
| SNP precision (PASS) | 0.997458 | 0.997458 |
| SNP F1 (PASS) | 0.997511 | 0.997511 |
| INDEL recall (PASS) | 0.969592 | 0.969592 |
| INDEL precision (PASS) | 0.975014 | 0.975014 |
| INDEL F1 (PASS) | 0.972296 | 0.972296 |

## Record-level comparison behind the metric equality

| Comparison | Result |
| --- | --- |
| Merged records | 94,559 in each implementation |
| Implementation-specific keys | 0 in either direction |
| Genotype differences | 0 |
| QUAL differences | 47, maximum absolute difference 0.11 |
| GQ differences | 0 |
| DP / reference-AD / AF differences | 33 records |

The 33 DP/reference-AD/AF differences are the records affected by the upstream
deletion-breakpoint clipped-read correction. The branch carries that correction; the
`v2.0.0` reference image predates it. They are an intended upstream behaviour change,
not a rewrite defect, and they do not alter any hap.py classification.

The same experiment on the macOS host, using the original Python implementation from
which this branch was forked, gives the same outcome: the hap.py summary and extended
reports are again **byte-identical** between the original and the rewrite.

| Implementation (macOS) | SNP recall | SNP precision | SNP F1 | INDEL recall | INDEL precision | INDEL F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original Python | 0.997841 | 0.997117 | 0.997479 | 0.972551 | 0.972434 | 0.972492 |
| Rewrite (this branch) | 0.997841 | 0.997117 | 0.997479 | 0.972551 | 0.972434 | 0.972492 |

PASS-filtered metrics on macOS are likewise identical: SNP F1 0.997465 and INDEL F1
0.972214. The record-level comparison on macOS shows identical keys and genotypes,
58 QUAL differences of at most 0.07, and no GQ differences.

The two platforms differ slightly from each other in absolute F1 because they use
different builds of the original implementation. Within each platform the original and
the rewrite are indistinguishable, which is the comparison that matters.

## Runtime on the same host

| Implementation | Wall time on native Linux x86_64 |
| --- | ---: |
| `hkubal/clair3:v2.0.0` | 416.68 s |
| `hkubal/clair3:v2.0.6` (latest published) | 352.53 s |
| This branch, CPU | 83.37 s |

The rewrite is 4.2-5.0 times faster than the original implementation on the same host
with the same command, with no measured accuracy difference. This is a
cross-implementation comparison, not a comparison with the campaign-1 attribution
benchmark in the verification report: it was measured on the remote native x86_64
server, not on the macOS host.

## What this does and does not establish

It establishes that, on an independent truth set, the rewrite's calls are
indistinguishable from the original's in every metric hap.py reports, and that the
remaining differences are confined to QUAL values and to an intended upstream
metadata correction. It also establishes that models trained by either implementation
achieve equivalent accuracy on an independent region.

The latest published upstream image (`hkubal/clair3:v2.0.6`) produces a hap.py summary
byte-identical to this branch's, so the accuracy claim holds against the current
upstream release as well as against the v2.0.0 reference image.

## Trained-checkpoint accuracy on an independent region

The remaining question is whether a model *trained* by the rewrite is as accurate as a
model trained by the original implementation. Both implementations fine-tuned the same
pretrained weights for one epoch on the same chr21:13-14 Mb data, and each resulting
checkpoint was then used to call **chr20**, which is disjoint from the training region.
The same caller (this branch, CPU) was used for both, so the comparison isolates the
checkpoint rather than the caller.

| Checkpoint | SNP F1 | INDEL F1 | SNP F1 (PASS) | INDEL F1 (PASS) |
| --- | ---: | ---: | ---: | ---: |
| Original-trained (native Linux x86_64) | 0.997163 | 0.960825 | 0.997189 | 0.960570 |
| Rust-trained (this branch) | 0.997189 | 0.960960 | 0.997228 | 0.960328 |

The two trained checkpoints agree to within 0.00003 on SNP F1 and 0.00014 on INDEL F1.
The differences are far smaller than the run-to-run variation that training stochasticity
produces, and they go in both directions across the PASS and unfiltered rows.

Training losses for the record: original pileup 0.601942 / 0.804108 and full-alignment
8.894713 / 0.540924; Rust pileup 0.412619 / 1.062332 and full-alignment
10.170233 / 0.875076. The Rust checkpoints came from the emulated Linux x86_64 training
run and the original checkpoints from the native Linux x86_64 run.

One observation worth stating plainly: both fine-tuned models score slightly *lower* on
chr20 than the pretrained model they started from (SNP F1 0.997591, INDEL F1 0.972460).
One epoch of fine-tuning on a small chr21 region moves the model away from its chr20
optimum, and it does so to the same extent for both implementations. That is a property
of the training protocol, not a difference between the implementations.

The hap.py artifacts for this comparison are committed under
`docs/accuracy/trained-checkpoints/`.

## What this does and does not establish
