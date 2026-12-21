# Fine-tuning Clair3 for a haploid fungus (*Pyricularia oryzae*)

This note records how we fine-tuned Clair3 for the rice blast fungus *Pyricularia oryzae*
(syn. *Magnaporthe oryzae*), a haploid filamentous ascomycete with a ~42 Mb,
repeat-rich genome and a separate high-copy mitochondrial genome.

It is written for anyone fine-tuning Clair3 on an organism that is neither human nor
bacterial, and most of it is about **truth labels rather than training settings**. The
training recipe is close to the defaults; almost all of the accuracy difference came from
deciding which labels to keep.

The resulting model is `r1041_e82_400bps_sup_v430_moryzae_finetuned`, archived under
BSD 3-Clause at **[doi:10.5281/zenodo.25050397](https://doi.org/10.5281/zenodo.25050397)**
in TensorFlow (trained with v1.0.10) and PyTorch (validated with v2.0.5) formats.

The work is described in full in a preprint: Gorbenko RA, Lagunin AA. Fine-tuning a nanopore
variant caller for the haploid rice blast fungus *Pyricularia oryzae*: label quality decides
indel accuracy. *bioRxiv*, 2026, **[doi:10.64898/2026.12.12.773510](https://doi.org/10.64898/2026.12.12.773510)**.
It is a preprint and has not been peer reviewed.

> **Chemistry.** The model was trained and evaluated on **R9.4.1-era** reads (Guppy 3–4).
> The name contains `r1041` only because the base model was
> `r1041_e82_400bps_sup_v430_bacteria_finetuned`. **It is not validated on R10.4.1 data.**

---

## 1. What we got, stated plainly

Benchmark: one isolate held out of training, called against an independent Illumina truth
set, in a 34 Mb high-confidence region. Confidence intervals are block bootstrap over
100 kb blocks, 2000 replicates.

| | Fine-tuned | `r941_prom_hac_g360+g422` (chemistry-matched) |
| --- | --- | --- |
| SNP F1 | 0.953 | 0.953 — indistinguishable |
| Indel F1 | **0.813** [0.771–0.852] | 0.754 [0.709–0.793] |
| Indel precision / recall | 0.93 / 0.72 | 0.79 / 0.72 |
| False indels in 34 Mb | **13** | 49 |

Indel ΔF1 **+0.059** [0.022–0.098] — the gain is entirely in precision at equal recall.

Three qualifications we would want to read if we were you:

- **SNPs gain nothing.** Existing Clair3 models already call fungal SNPs at this
  benchmark's ceiling. If SNPs are all you need, fine-tuning is not worth it.
- **Low-complexity sequence erases the gain.** In a second benchmark that keeps
  low-complexity regions, the two models are indistinguishable (ΔF1 +0.010, CI includes
  zero). Most Illumina-confirmed indels there are homopolymer length changes that no model
  resolves well.
- **Do not compare against a mismatched chemistry.** Our model beats the R10.4.1 bacterial
  model by indel F1 0.813 vs 0.272, but that number mostly measures an R10.4.1 model
  applied to R9.4.1 reads, not "fungal vs bacterial". The chemistry-matched comparison
  above is the one that measures fine-tuning.

---

## 2. The central problem: assembly-derived indel labels are mostly wrong

For a non-model organism there is no Genome in a Bottle truth set. The usual substitute is
an assembly of the same isolate, aligned to the reference. The trap is that **if the
assembly was built from the same sequencing technology, its systematic errors become
training labels**, and both training and benchmarking then reward reproducing them.

We measured this directly, using independent Illumina reads for the same isolates:

| Assembly input | SNP labels confirmed by Illumina | Indel labels confirmed by Illumina |
| --- | --- | --- |
| ONT MinION (Canu) | 98.4–99.7% | **47.5–50.0%** |
| PacBio / PromethION (Canu) | 98.4–99.7% | 84–85% |

Roughly half of the indel labels from ONT-based assemblies were not real. Training on them
produced a model that reproduced assembly errors: indel F1 0.724 with uncleaned labels
versus 0.813 after cleaning, the single largest effect we observed.

**If you have no second technology**, the defensible option is to drop indel labels rather
than trust them. For one isolate without Illumina data we masked ±10 bp around every
assembly indel and kept SNP labels only.

**Beware circular evaluation.** One of our test isolates had only ONT data, so its truth
assembly was built from the same reads being called. On that isolate the uncleaned-label
model scores *better* — exactly what you expect when part of the truth consists of
nanopore assembly errors. Any benchmark whose truth derives from the reads under test
measures self-consistency, not accuracy.

---

## 3. Building the training regions

### 3.1 Trusted regions from the assembly

Align the assembly to the reference with `nucmer` (MUMmer4), take truth variants with
`show-snps -C`, and build regions from `dnadiff` many-to-many blocks minus repeats
(self-alignment multi-copy segments ≥500 bp at ≥80% identity, plus `dustmasker`
low-complexity sequence).

**Then subtract every reference position covered by more than one raw nucmer alignment.**
This step is easy to miss and cost us 2.2–2.6 Mb per isolate — 6–7% of the trusted region.
`show-snps -C` silently drops SNPs at ambiguously aligned positions, while the
many-to-many blocks still mark those positions as trusted. The result is real SNPs
labelled as reference: the worst kind of training label, because the model is actively
taught to miss them.

### 3.2 Callable regions from the second technology

Trim, align and call the Illumina reads with two independent haploid callers
(`bcftools call --ploidy 1` and `freebayes -p 1`), normalise, and take the intersection at
allele fraction ≥0.9, QUAL ≥30, depth ≥10.

Two details that bite:

- **Use `samtools depth -J`.** Without it, deleted bases count as depth 0, so every true
  deletion punches a hole in your callable region. Section 5 explains why that one is
  worse than it sounds.
- **Compute depth thresholds separately for the mitochondrial genome.** Mitochondrial
  depth was 5–60× nuclear (median 567–4831× vs 70–118×). A single genome-wide median
  silently drops the whole mitochondrion — which, for a fungus, is where several
  fungicide-resistance markers live.

### 3.3 Cleaning

Training region = trusted ∩ callable, minus ±10 bp around every disagreement between the
two truth sets (exact allele match after normalisation, `bcftools isec`). Training truth =
assembly truth minus the disagreeing variants. Inside that region every label is supported
by two independent technologies.

---

## 4. Training settings

Base model `r1041_e82_400bps_sup_v430_bacteria_finetuned` — the haploid bacterial
fine-tune is a better starting point for a haploid genome than a human model.

- Reads subsampled to ~100×, aligned with `minimap2 -ax map-ont`, downsampled to 80, 60,
  40 and 20% for multi-depth training.
- Truth unified with the reads by Representation Unification (haploid).
- `CreateTrainingTensor` inside the training regions, non-variant ratio 1; one chromosome
  held out as the validation set.
- `Train.py`, learning rate **5 × 10⁻⁷**, up to 10 epochs, defaults otherwise (focal loss,
  RAdam + Lookahead), `--add_indel_length True` for the full-alignment network.
- Checkpoint with minimum validation loss. Ours was reached early — epoch 2 for
  full-alignment, epoch 1 for pileup — on 264,899 full-alignment tensors.

Training ran on **8 CPU cores**. Profiling showed `Train.py` to be limited by HDF5 reading,
with no meaningful speed-up on a T4 GPU, so a GPU is not required at this data scale.

A useful sanity baseline: compute the validation loss of the *unmodified* base model on
the same validation bins, with the loss and data order of `Train.py`. That gives an
"epoch 0" to compare against, and tells you immediately whether fine-tuning is doing
anything.

---

## 5. Audit what is actually in your bins

This is the hardest lesson we learned, and it is the one we would most like to pass on.

One of our models called **1 of 276 true deletions**. Validation loss looked fine. Nothing
errored. The cause was two innocuous things meeting:

1. The callable region was built from depth without `samtools depth -J`, so every true
   deletion left a one-base hole in the BED.
2. Clair3's training-array builder tested positions against the training BED with a
   1-based position on a 0-based interval tree (`clair3/utils.py`, `is_region_in`), i.e.
   it checked the base *after* the variant start — for a deletion, the first deleted base,
   which sat exactly in that hole.

Every deletion was therefore dropped from training, silently. The `DelDel` class count in
the full-alignment bins was **0**, against 5914 in the previous round.

**So: count label classes in the bins after every change to the regions or the truth, and
fail the run if a class is empty.** A one-line guard would have caught this immediately.
We now check `DelDel > 0` before training starts. This defect is reported as
[#489](https://github.com/HKU-BAL/Clair3/issues/489).

### A related asymmetry worth knowing

Left-normalised homopolymer indels are anchored on the base *before* the run. So a
deletion inside a masked homopolymer has its deleted bases inside the mask, while an
insertion at the same place is anchored outside it. The deletion gets excluded from
training and dropped by `vcfdist` as a border variant; the insertion is kept. On our
held-out isolate this affected 157 of 276 deletions.

The fix is symmetry: **extend the low-complexity mask by 1 bp to the left** before
subtracting it from training and evaluation regions, so insertions and deletions are
treated alike.

---

## 6. Other defects this exposed

Haploid, sparse, non-human truth exercises code paths that human benchmarks never reach.
Six defects surfaced; the maintainers fixed five of them in v2.0.4 (PR #473):

| | Symptom | Issue |
| --- | --- | --- |
| 1 | `SplitExtendBed` drops the last region (no final flush) | [#466](https://github.com/HKU-BAL/Clair3/issues/466) |
| 2 | `CreateTrainingTensor` raises `IndexError` for candidates <16 bp from contig ends | [#467](https://github.com/HKU-BAL/Clair3/issues/467) |
| 3 | `Tensor2Bin` stops at the first empty batch after ratio filtering, truncating bins | [#468](https://github.com/HKU-BAL/Clair3/issues/468) |
| 4 | `Train.py`: bins with <2000 tensors give a negative dataset size | [#469](https://github.com/HKU-BAL/Clair3/issues/469) |
| 5 | `Train.py`: a hard-coded `'_20_' not in f` silently excludes the 20%-depth bins of the multi-depth recipe | [#470](https://github.com/HKU-BAL/Clair3/issues/470) |
| 6 | Training-array builder tests a 1-based position against a 0-based interval tree | [#489](https://github.com/HKU-BAL/Clair3/issues/489) |

Three of these are silent: they shrink or skew the training set without an error message.
That is the common thread, and the reason for the advice in Section 5.

A further note if you train with v1 and deploy with v2: converting TensorFlow checkpoints
with `convert_tf_checkpoint_to_torch.py` under **Keras 3 (TensorFlow ≥ 2.16) restored no
weights and reported no error** ([#488](https://github.com/HKU-BAL/Clair3/issues/488),
fixed in PR #490). The failure is total rather than gradual — the resulting model scores
F1 0.000 — so a single smoke call on a known variant catches it. Always verify a converted
model reproduces the original's calls before releasing it.

---

## 7. Checklist

If you are fine-tuning Clair3 for a non-human organism:

- [ ] Do you have truth from a technology **independent** of the reads you will call?
      If not, drop indel labels rather than trust them.
- [ ] Have you measured what fraction of your indel labels a second technology confirms?
- [ ] Did you subtract positions covered by more than one raw alignment from the
      trusted region?
- [ ] Did you build depth with `samtools depth -J`?
- [ ] Did you use a separate depth threshold for organelle genomes?
- [ ] Did you extend low-complexity masks 1 bp to the left?
- [ ] Did you count label classes in the bins, and fail the run if one is empty?
- [ ] Is your benchmark truth independent of the reads under test?
- [ ] Are you comparing against a **chemistry-matched** baseline model?

---

## 8. Reproducing this

The whole computation — download, truth construction, tensors, training, evaluation,
packaging — is one notebook, `training/full_run_clair3_moryzae.ipynb`, in the
[onsiteseq_rice](https://gitverse.ru/onsiteseq/onsiteseq_rice) repository. Full retraining
from public reads takes about a day and a half on 8 CPU cores, most of it downloads,
alignment and tensor generation.

All reads and assemblies are public:

| Isolate | ONT run | Assembly (truth) | Assembly input | Role | Illumina WGS |
| --- | --- | --- | --- | --- | --- |
| FJ95085 | SRR30308171 | GCA_050157855.1 | ONT, Canu 2.2 | train | SRR30308170 |
| 95HPH-4 | SRR30308157 | GCA_050157325.1 | ONT, Canu 2.2 | train | — |
| Guy11 | SRR25731892 | GCA_050157985.1 | PacBio, Canu 2.2 | train | SRR25731893 |
| O-135 | SRR25731889 | GCA_043231925.1 | ONT, Canu 1.9 | train | SRR25731890 |
| O-137 | SRR25731887 | GCA_043231915.1 | ONT, Canu 2.2.1 | train | SRR25731888 |
| O-219 | SRR25731885 | GCA_043231905.1 | ONT, Canu 2.2.1 | **held out** | SRR25731886 |
| T3 | SRR25534138 | GCA_030718865.1 | ONT, Canu 2.2 | external test (wheat) | — |

Reference: *P. oryzae* 70-15 MG8 (GCF_000002495.2), extended with the Guy11 mitochondrial
genome (OP095391.1, 34,865 bp), which MG8 lacks. Chromosome 7 (NC_017854.1) was held out
for validation.

Note that 95HPH-4 and T3 have no Illumina data: 95HPH-4 is the isolate whose indel labels
were dropped (Section 2), and T3 is the circular-evaluation caveat.

The preprint linked at the top of this note describes the work in full.

One practical note on downloads: two of our seven ONT FASTQ files matched the expected
size exactly but failed the ENA `fastq_md5` check. After a dropped connection the ENA
server writes a short XML error message into the response body, and `wget -c` resumes
*after* it. Always check `fastq_md5`, not file size.

---

*Contributed by the OnSiteSeq group. Questions about the model are welcome at
[HKU-BAL/Clair3#498](https://github.com/HKU-BAL/Clair3/issues/498).*
