<div align="center">
  <a href="https://en.wiktionary.org/wiki/%E7%9C%BC" target="_blank">
    <img src="docs/images/clair3_logo.png" width="110" height="90" alt="Clair3">
  </a>

  <h1>Clair3</h1>

  <p><b>Symphonizing pileup and full-alignment for deep-learning-based long-read variant calling</b></p>

  <p>
    <a href="https://opensource.org/licenses/BSD-3-Clause"><img src="https://img.shields.io/badge/License-BSD%203--Clause-blue.svg" alt="License"></a>
    <a href="http://bioconda.github.io/recipes/clair3/README.html"><img src="https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat" alt="install with bioconda"></a>
    <a href="https://hub.docker.com/r/hkubal/clair3"><img src="https://img.shields.io/badge/docker-hkubal%2Fclair3-blue.svg" alt="Docker"></a>
  </p>
</div>

---

**Contact:** Ruibang Luo, Zhenxian Zheng, Xian Yu, Minggao He

**Email:** rbluo@cs.hku.hk · zxzheng@cs.hku.hk · yuxian@connect.hku.hk · dwzad@connect.hku.hk

---

## Introduction

**Clair3** is a germline small-variant caller for long-read sequencing. It combines two complementary models to balance speed and accuracy:

- **Pileup calling** — fast, handles the majority of variant candidates from summarized alignment statistics.
- **Full-alignment calling** — computationally intensive, resolves uncertain candidates from haplotype-resolved full alignments.

Clair3 is the 3rd generation of [Clair](https://github.com/HKU-BAL/Clair) (2nd) and [Clairvoyante](https://github.com/aquaskyline/Clairvoyante) (1st).

### Looking for a different variant caller?

| Use case | Tool |
| --- | --- |
| Germline on **long-read RNA-seq** | [Clair3-RNA](https://github.com/HKU-BAL/Clair3-RNA) |
| Somatic, **paired tumor/normal** | [ClairS](https://github.com/HKU-BAL/ClairS) |
| Somatic, **tumor-only** | [ClairS-TO](https://github.com/HKU-BAL/ClairS-TO) |

### Agent Skill

[Clair-skills](https://github.com/HKU-BAL/Clair-skills) is a plug-in for agentic AI coding assistants (Claude Code, Cursor, Codex, …) that covers the entire Clair suite. It helps the agent pick the right tool and model, generate ready-to-run commands, and analyze results.

---

## Contents

- [Latest Updates](#latest-updates)
- [Installation](#installation) — [Docker](#option-1-docker) · [Singularity](#option-2-singularity) · [Bioconda](#option-3-bioconda) · [Step-by-step (Conda)](#option-4-step-by-step-conda)
- [Pre-trained Models](#pre-trained-models)
- [Quick Demo](#quick-demo)
- [Usage](#usage)
- [Advanced Topics](#advanced-topics) — [Dwelling time](#dwelling-time-feature) · [Amplicon data](#dealing-with-amplicon-data) · [Postprocessing](#postprocessing-scripts)
- [Reference](#reference) — [Folder structure](#folder-structure-and-submodules) · [Training data](#training-data) · [VCF/GVCF formats](#vcfgvcf-output-formats) · [Model training guides](#model-training-guides)
- [Citation](#citation)

---

## Latest Updates
### v2.0.6 — *Nov 27, 2026*
- **[#475](https://github.com/HKU-BAL/Clair3/pull/475) — Faster tensor preparation, lower peak memory.** Pileup preparation skips bases outside candidate windows, uses 32-bit pileup counts, allocates indel counters only when needed and caches repeated gVCF likelihoods; full-alignment generation no longer scans every reference base. Native output is unchanged, but `libclair3` must be rebuilt.
- **[#486](https://github.com/HKU-BAL/Clair3/pull/486) — AMD image: `pip` is no longer shadowed.** `Dockerfile.amd` keeps pypy outside the CPython venv, so `pip3` installs into the venv instead of pypy.
- **[#488](https://github.com/HKU-BAL/Clair3/pull/488) — Model conversion supports Keras 3.** `convert_tf_checkpoint_to_torch.py` reads the checkpoint tensors directly, so it works with both TensorFlow 2.15 (Keras 2) and 2.16+ (Keras 3), and stops with an error instead of writing an untrained `.pt` when a weight cannot be matched ([Issue#488](https://github.com/HKU-BAL/Clair3/issues/488)).
- **[#489](https://github.com/HKU-BAL/Clair3/pull/489) — BED off-by-one in the training filters.** Truth variants and candidate tensors now test the 1-based anchor base against the 0-based BED, so variants on the last base of a region and deletions next to a BED gap are no longer dropped ([Issue#489](https://github.com/HKU-BAL/Clair3/issues/489)).
- **[#493](https://github.com/HKU-BAL/Clair3/pull/493) — Indel allele frequency.** Reads clipped at a deletion breakpoint are no longer counted as reference support, fixing inflated reference counts and deflated AF at those candidates.
- **New prebuilt ROCm image:** `hkubal/clair3:v2.0.6_amd` (rolling tag `hkubal/clair3:amd`), with kernels for both gfx942 (MI300X) and gfx950 (MI350X/MI355X). See [GPU (AMD Instinct ROCm on Linux)](#gpu-amd-instinct-rocm-on-linux).

<details>
<summary><b>v2.0.5 – v2.0.0</b> (click to expand)</summary>

### v2.0.5 — *Oct 28, 2026*
- **[#480](https://github.com/HKU-BAL/Clair3/pull/480) — AMD Instinct (ROCm) GPUs.** Adds `Dockerfile.amd` and a `rocm-smi` fallback in the GPU scheduler. Tested on MI300X (gfx942) and MI355X (gfx950); NVIDIA/CUDA behaviour is unchanged.
- **[#481](https://github.com/HKU-BAL/Clair3/pull/481) — CRAM 3.1 input.** `libclair3` now links htslib 1.24 instead of 1.15.1, and the `--disable_c_impl` path passes the reference to `samtools mpileup` and handles the match symbols it then emits, so CRAM 3.1 records decode ([Issue#453](https://github.com/HKU-BAL/Clair3/issues/453)).
- **[#474](https://github.com/HKU-BAL/Clair3/pull/474) — `getMyMaxItem` boundary fix.** The loop read one element past the end of the array; it now stops at the last element, with a regression test.
- **[#465](https://github.com/HKU-BAL/Clair3/pull/465) — `CheckEnvs` error messages.** Two `format()` calls had mismatched placeholder counts; one raised `IndexError` instead of printing the message it was meant to show.

### v2.0.4 — *Oct 5, 2026*
- `--device=cuda:N` now runs on the requested physical GPU. The GPU scheduler mixed up the 0-based indices of the *visible* devices with physical GPU ids, so `--device=cuda:3` handed every worker `--gpu_id 0` and the job landed on GPU 0; setting `CUDA_VISIBLE_DEVICES` by hand failed the same way, because the worker overwrote it with that logical index ([Issue#472](https://github.com/HKU-BAL/Clair3/issues/472)). A requested device that does not exist on the host is now refused with a clear message instead of silently falling back to GPU 0.
- Fixed `SplitExtendBed` silently dropping the last BED region — the pending merged region was only written out when the *next* non-overlapping region arrived, so a single-region (whole-contig) BED produced an empty file, and downstream steps failed with a chunk region of `ctg:nan-nan` ([Issue#466](https://github.com/HKU-BAL/Clair3/issues/466)).
- Fixed training-tensor generation abandoning the tensor stream at the first candidate batch that contained no truth variants. With `--maximum_non_variant_ratio` set, such a batch is emptied by the ratio filter and was treated as end-of-input, silently truncating the output bin and then killing the producer with `BrokenPipeError` — common on sparse truth sets and small genomes ([Issue#468](https://github.com/HKU-BAL/Clair3/issues/468)).
- Fixed `Train` computing a negative chunk count for bin files holding fewer tensors than one batch, which made `size of dataset` and `total training steps` negative and aborted training with `ValueError: Empty logs` ([Issue#469](https://github.com/HKU-BAL/Clair3/issues/469)).
- `Train` no longer drops training bins by an implicit rule ([Issue#470](https://github.com/HKU-BAL/Clair3/issues/470)). The old hardcoded `_20_` substring check never matched the documented `bin_<sample>_<depth>_<contig>` naming -- so it did not in fact hold out chr20 -- while it did silently drop bins whose **depth** token was 20 (e.g. bins from 20% downsampling). Nothing is excluded unless you ask for it with `--exclude_training_contigs` (matched against the contig field of the bin name), and every excluded bin is logged. The pre-trained models hold chr20 out upstream, by omitting it from the `CHR` array and using a BED without chr20. See ([pileup_training](https://github.com/HKU-BAL/Clair3/blob/main/docs/pileup_training.md)).

### v2.0.3 — *Sep 3, 2026*
- Adds a `--gender` option so that variant calling handles the sex chromosomes (chrX/chrY) with the correct ploidy. For details on X,Y support, please see ([gender_option](https://github.com/HKU-BAL/Clair3/blob/main/docs/gender_option.md)).
- Replaces shell calls to `gzip` with `pigz`, which is already an explicit dependency, so decompression/compression no longer fails in minimal environments where `gzip` is missing ([Issue#455](https://github.com/HKU-BAL/Clair3/issues/455)).
- Returns a non-zero exit code when BAM/CRAM input cannot be decoded (e.g., a CRAM decode error) instead of silently emitting an empty VCF with exit code 0 ([Issue#453](https://github.com/HKU-BAL/Clair3/issues/453)).

### v2.0.2 — *Jun 25, 2026*

- Always emit a valid, indexed VCF/gVCF when no variants are found ([Issue#447](https://github.com/HKU-BAL/Clair3/issues/447)).
- Fail early with clear guidance, instead of crashing, when a move-table `*_with_mv` model is run without `--enable_dwell_time` ([Issue#437](https://github.com/HKU-BAL/Clair3/issues/437)).
- Use the longphase conda package on all platforms (longphase now supports linux-aarch64) instead of compiling it at build time ([PR#64876](https://github.com/bioconda/bioconda-recipes/pull/64876)). 
- Re-bundle pre-trained models (single pre-packaged archive extracted to \${PREFIX}/bin/models/), restoring bundled models removed since v2.0.0 ([Issue#446](https://github.com/HKU-BAL/Clair3/issues/446)). 

### v2.0.1 — *Apr 27, 2026*

- Added the ONT `r1041_e82_400bps_sup_v520_with_mv` signal-aware (move-table) model for Dorado v5.2 SUP basecalled data ([#428](https://github.com/HKU-BAL/Clair3/issues/428)).
- Added a pre-built **GPU Docker image** `hkubal/clair3:v2.0.1_gpu` (CUDA 12.1, PyTorch). See [GPU (NVIDIA CUDA on Linux)](#gpu-nvidia-cuda-on-linux) ([#433](https://github.com/HKU-BAL/Clair3/issues/433)).
- Fixed `clair3_version` shown in VCF headers — previously stuck at `1.2.0` regardless of installed version ([#432](https://github.com/HKU-BAL/Clair3/issues/432)).
- Fixed `SortVcf` writing pileup `RefCall` entries when no variants were found, instead of an empty VCF ([#436](https://github.com/HKU-BAL/Clair3/issues/436)).

### v2.0.0 — *Feb 9, 2026* &nbsp; **(Major release)**

A preprint describing the performance of Clair3 v2 is available on [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.02.13.705285v1).

- **PyTorch migration.** The deep-learning backend moved from TensorFlow to PyTorch. **v1 TensorFlow models are _not_ compatible with v2** (including the TF models ONT provides via Rerio). Use the [Converted Rerio Clair3 Models (PyTorch)](https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/), or convert your own with the [Model Migration Guide](docs/model_migration_guide.md). Pre-trained PyTorch models: [download here](https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/).
- **Signal-aware variant calling for ONT.** Pass `--enable_dwell_time` on BAMs with Dorado `mv` tags (requires `--emit-moves`). See [Dwelling Time Feature](docs/dwelling_time.md).
- **New Python runner.** `run_clair3.sh` was reconstructed as `run_clair3.py`; both remain usable.
- **Checkpoint format.** TF `.index`/`.data` → PyTorch `.pt`.

</details>

### v1.2.0 — *Aug 1, 2025*

Native GPU support on Linux (NVIDIA CUDA and AMD Instinct ROCm) and Apple Silicon. Clair3 on GPU runs **~5× faster than CPU**. See the [GPU Quick Start](docs/gpu_quick_start.md).

<div align="center">
  <img src="docs/images/clair3_gpu_benchmark.png" width="400" alt="Clair3 GPU benchmark">
</div>

<details>
<summary><b>Earlier versions</b> (v1.1.x and older — click to expand)</summary>

**v1.1.2 — Jul 10, 2025.** Boundary check for an insertion immediately followed by soft-clipping ([#394](https://github.com/HKU-BAL/Clair3/issues/394), @[dpryan79](https://github.com/dpryan79)). Parallel-job exit-code checking; pipeline now exits immediately on any job failure ([#392](https://github.com/HKU-BAL/Clair3/issues/392), @[SamStudio8](https://github.com/SamStudio8)).

**v1.1.1 — May 19, 2025.** Fixed the malformed VCF header on AWS ([#380](https://github.com/HKU-BAL/Clair3/issues/380)). Added an R10.4.1 model fine-tuned on 12 [bacterial genomes](https://elifesciences.org/reviewed-preprints/98300) ([notes](docs/fine-tuning_Clair3_with_12_bacteria_samples.pdf), @[wshropshire](https://github.com/wshropshire)).

**v1.1.0 — Apr 8, 2025.** Removed `parallel` version checking ([#377](https://github.com/HKU-BAL/Clair3/issues/377)).

**v1.0.11 — Mar 19, 2025.** Added `--enable_variant_calling_at_sequence_head_and_tail` to call variants in the first/last 16 bp of a sequence (use with caution — less reliable alignments and less context; [#257](https://github.com/HKU-BAL/Clair3/issues/257)). Added `--output_all_contigs_in_gvcf_header` ([#371](https://github.com/HKU-BAL/Clair3/issues/371)). Added postprocessing `AddPairEndAlleleDepth` (PEAD tag, Bin Guan, NEI). Fixed AF format in GVCF output ([#365](https://github.com/HKU-BAL/Clair3/issues/365)). Added a [split-into-haplotypes calling workflow](docs/split_haplotype_into_haploid_calling.md). `set -o pipefail` in `run_clair3.sh` ([#368](https://github.com/HKU-BAL/Clair3/issues/368)). Clarified parameter docs ([#369](https://github.com/HKU-BAL/Clair3/issues/369)).

**v1.0.10 — Jul 28, 2024.** Fixed an out-of-range bug in non-human GVCF output ([#317](https://github.com/HKU-BAL/Clair3/issues/317)). Faster amplicon calling via `--chunk_num=-1` ([#306](https://github.com/HKU-BAL/Clair3/issues/306)). LongPhase bumped to 1.7.3 ([#321](https://github.com/HKU-BAL/Clair3/issues/321)).

**v1.0.9 — May 15, 2024.** Fixed VCF header ([#305](https://github.com/HKU-BAL/Clair3/pull/305)); updated `DP` FORMAT description.

**v1.0.8 — Apr 29, 2024.** Fixed occasional quality-score differences between VCF and GVCF output. LongPhase bumped to 1.7.

**v1.0.7 — Apr 7, 2024.** Memory guards for full-alignment C implementation ([#286](https://github.com/HKU-BAL/Clair3/pull/286)). Raised max mpileup coverage to 2^20 ([#292](https://github.com/HKU-BAL/Clair3/pull/292)). LongPhase bumped to 1.6.

**v1.0.6 — Mar 15, 2024.** Stack-overflow fix at very high coverage ([#282](https://github.com/HKU-BAL/Clair3/issues/282)). Reference caching for CRAM ([#278](https://github.com/HKU-BAL/Clair3/pull/278)). Fixed RefCall outputs when FA model calls no variant ([#271](https://github.com/HKU-BAL/Clair3/issues/271)). Fixed min-coverage filtering ([#262](https://github.com/HKU-BAL/Clair3/issues/262)). `--min_snp_af` / `--min_indel_af` default to 0.0 when `--vcf_fn` is set ([#261](https://github.com/HKU-BAL/Clair3/issues/261)).

**v1.0.5 — Dec 20, 2023.** Fixed multi-allelic AF at very high coverage ([#241](https://github.com/HKU-BAL/Clair3/issues/241)). `--base_err` and `--gq_bin_size` to reduce excess `./.` in GVCF ([#220](https://github.com/HKU-BAL/Clair3/issues/220)).

**v1.0.4 — Jul 11, 2023.** Command line and reference source now in VCF header. Fixed AF for 1/2 genotypes. Added AD tag.

**v1.0.3 — Jun 20, 2023.** Colon `:` allowed in reference sequence names ([#203](https://github.com/HKU-BAL/Clair3/issues/203)).

**v1.0.2 — May 22, 2023.** Added PacBio HiFi Revio model. Fixed halt on too few variant candidates ([#198](https://github.com/HKU-BAL/Clair3/issues/198)).

**v1.0.1 — Apr 24, 2023.** WhatsHap bumped to 1.7 (~15% faster haplotagging, [#193](https://github.com/HKU-BAL/Clair3/issues/193)). Fixed PL when ALT is N ([#191](https://github.com/HKU-BAL/Clair3/issues/191)).

**v1.0.0 — Mar 6, 2023.** Clair3 version in VCF header ([#141](https://github.com/HKU-BAL/Clair3/issues/141)). NumPy int fix ([#165](https://github.com/HKU-BAL/Clair3/issues/165)). IUPAC → N by default, keep with `--keep_iupac_bases` ([#153](https://github.com/HKU-BAL/Clair3/issues/153)). Added `--use_{longphase,whatshap}_for_intermediate_phasing` / `--use_{longphase,whatshap}_for_final_output_phasing` / `--use_whatshap_for_final_output_haplotagging` ([#164](https://github.com/HKU-BAL/Clair3/issues/164)). Fixed Docker shell under host user mode ([#175](https://github.com/HKU-BAL/Clair3/issues/175)).

**v0.1-r12 — Aug 19, 2022.** CRAM input ([#117](https://github.com/HKU-BAL/Clair3/issues/117)). Python 3.9, TensorFlow 2.8, Samtools 1.15.1, WhatsHap 1.4. `DP` now shows raw coverage for pileup calls ([#128](https://github.com/HKU-BAL/Clair3/issues/128)). Illumina representation-unification fix ([#110](https://github.com/HKU-BAL/Clair3/issues/110)). LongPhase 1.3.

**v0.1-r11 minor 2 — Apr 16, 2022.** Fixed missing non-variant GVCF positions at chunk boundaries. Reduced GVCF memory footprint ([#88](https://github.com/HKU-BAL/Clair3/issues/88)).

**v0.1-r11 — Apr 4, 2022.** ~2.5× faster on ONT Q20 data with pileup and full-alignment feature generation in C. LongPhase as a phasing option (`--longphase_for_phasing`). `--min_coverage`, `--min_mq`, `--min_contig_size`. CSI index support ([#90](https://github.com/HKU-BAL/Clair3/issues/90)). See [Notes on r11](docs/v0.1_r11_speedup.md).

**v0.1-r10 — Jan 13, 2022.** Added the Guppy5 model `r941_prom_sup_g5014` ([benchmarks](docs/guppy5_20220113.md)); applicable to `sup`, `hac`, `fast` reads. The older `r941_prom_sup_g506` was obsoleted. Added `--var_pct_phasing`.

**v0.1-r9 — Dec 1, 2021.** `--enable_long_indel` for indel calls >50 bp ([benchmarks](docs/indel_gt50_performance.md), [#64](https://github.com/HKU-BAL/Clair3/issues/64)).

**v0.1-r8 — Nov 11, 2021.** `--enable_phasing` to emit WhatsHap-phased VCF ([#63](https://github.com/HKU-BAL/Clair3/issues/63)). Fixed unexpected program termination on success.

**v0.1-r7 — Oct 18, 2021.** ONT `var_pct_full` raised 0.3 → 0.7 (+~0.2% indel F1). Fall-through to next-likely variant on low coverage ([#53](https://github.com/HKU-BAL/Clair3/pull/53)). Streamlined training. `mini_epochs` in `Train.py` ([#60](https://github.com/HKU-BAL/Clair3/pull/60)). GVCF intermediates now lz4-compressed (5× smaller). `--remove_intermediate_dir` ([#48](https://github.com/HKU-BAL/Clair3/issues/48)). ONT models renamed per [Medaka](https://github.com/nanoporetech/medaka/blob/master/medaka/options.py#L22) convention. Training-data leakage fixed ([#57](https://github.com/HKU-BAL/Clair3/issues/57)).

**ONT-provided models — Sep 23, 2021.** ONT also provides chemistry-/basecaller-specific Clair3 models via [Rerio](https://github.com/nanoporetech/rerio).

**v0.1-r6 — Sep 4, 2021.** Reduced `SortVcf` memory ([#45](https://github.com/HKU-BAL/Clair3/issues/45)). Lower `ulimit -n` requirement ([#47](https://github.com/HKU-BAL/Clair3/issues/47)). Clair3-Illumina in bioconda ([#42](https://github.com/HKU-BAL/Clair3/issues/42)).

**v0.1-r5 — Jul 19, 2021.** Training-data generator fix to avoid Tensorflow segfaults. Simplified Dockerfile. Fixed ALT output for reference calls. Fixed multi-allelic AF ([ACGT]Del). AD tag in GVCF. `--call_snp_only` ([#40](https://github.com/HKU-BAL/Clair3/issues/40)). Pileup/FA validity checks ([#32](https://github.com/HKU-BAL/Clair3/issues/32), [#38](https://github.com/HKU-BAL/Clair3/issues/38)).

**v0.1-r4 — Jun 28, 2021.** Bioconda install. ONT Guppy2 model ([benchmarks](docs/guppy2.md) — must be used on Guppy2-or-earlier data). [Colab notebooks](colab). Fix on too few variant candidates ([#28](https://github.com/HKU-BAL/Clair3/issues/28)).

**v0.1-r3 — Jun 9, 2021.** `ulimit -u` check with auto-retry on failed jobs ([#20](https://github.com/HKU-BAL/Clair3/issues/20), [#23](https://github.com/HKU-BAL/Clair3/issues/23), [#24](https://github.com/HKU-BAL/Clair3/issues/24)). ONT Guppy5 model ([benchmarks](docs/guppy5.md)).

**v0.1-r2 — May 23, 2021.** BED out-of-range fix ([#12](https://github.com/HKU-BAL/Clair3/issues/12)). Both `.bam.bai` and `.bai` accepted ([#10](https://github.com/HKU-BAL/Clair3/issues/10)). Boundary and package version checks.

**v0.1-r1 — May 18, 2021.** Relative paths in Conda ([#5](https://github.com/HKU-BAL/Clair3/issues/5)). `taskset` CPU-core visibility fix and Singularity image ([#6](https://github.com/HKU-BAL/Clair3/issues/6)).

**v0.1 — May 17, 2021.** Initial release.

</details>

---

## Installation

> **Pick the right install method for your hardware:**
> - **CPU** → Docker (Option 1), Singularity (Option 2), or Bioconda (Option 3).
> - **NVIDIA GPU (Linux)** → Docker GPU (Option 1) or Singularity GPU (Option 2); fall back to Step-by-step (Option 4) if unsupported.
> - **AMD Instinct GPU (Linux, ROCm)** → prebuilt image `hkubal/clair3:amd` (see [GPU (AMD Instinct ROCm on Linux)](#gpu-amd-instinct-rocm-on-linux)); Bioconda + ROCm PyTorch and building from `Dockerfile.amd` remain alternatives.
> - **Apple Silicon (M1/M2/M3/M4)** → Step-by-step (Option 4).
>
> See the [GPU Quick Start](docs/gpu_quick_start.md) for tuned settings.

### Option 1. Docker

Pre-built image: [hkubal/clair3](https://hub.docker.com/r/hkubal/clair3).

> **Use absolute paths** for `INPUT_DIR` and `OUTPUT_DIR`.

#### CPU

```bash
INPUT_DIR="[YOUR_INPUT_FOLDER]"        # e.g. /home/user1/input  (absolute path)
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"      # e.g. /home/user1/output (absolute path)
THREADS="[MAXIMUM_THREADS]"            # e.g. 8
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:latest \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \                       ## {ont,hifi,ilmn}
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR}
```

> `python3 /opt/bin/run_clair3.py` can replace `/opt/bin/run_clair3.sh` in the command above.

#### GPU (NVIDIA CUDA on Linux)

Image: `hkubal/clair3:gpu` (built on CUDA 12.1).

**Requirements**

- NVIDIA driver ≥ 530.30.02.
- [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html) installed on the host.

```bash
docker run -it --gpus all \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:gpu \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \                       ## {ont,hifi,ilmn}
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR} \
    --use_gpu
```

**Notes**

- Select specific GPUs with `--gpus '"device=0,1"'` (Docker) and `--device=cuda:0,1` (Clair3).
- **AMD Instinct (ROCm):** use the prebuilt `hkubal/clair3:amd` image below and run with `--device=/dev/kfd --device=/dev/dri --group-add=video` instead of `--gpus all`. Bioconda + ROCm PyTorch and building from `Dockerfile.amd` remain alternatives (see the [GPU Quick Start](docs/gpu_quick_start.md#amd-instinct-rocm-prebuilt-image)).
- If the image does not work on your setup (unsupported driver/CUDA, no NVIDIA Container Toolkit, Apple Silicon, etc.), fall back to [Step-by-step (Option 4)](#option-4-step-by-step-conda).

#### GPU (AMD Instinct ROCm on Linux)

Image: `hkubal/clair3:amd` (ROCm PyTorch; kernels for gfx942 and gfx950). The versioned image is `hkubal/clair3:v2.0.6_amd`.

**Requirements**

- The `amdgpu` kernel driver on the host. No system ROCm and no container toolkit are needed — the image bundles its own ROCm SDK and the GPU is passed through with `--device`.

```bash
docker run -it \
  --device=/dev/kfd --device=/dev/dri --group-add=video \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:amd \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \                       ## {ont,hifi,ilmn}
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR} \
    --use_gpu
```

See the [GPU Quick Start](docs/gpu_quick_start.md#amd-instinct-rocm-prebuilt-image) for per-architecture notes.

### Option 2. Singularity

> **Use absolute paths** for `INPUT_DIR` and `OUTPUT_DIR`.

#### CPU

```bash
conda config --add channels defaults
conda create -n singularity-env -c conda-forge singularity -y
conda activate singularity-env

singularity pull docker://hkubal/clair3:latest

singularity exec \
  -B ${INPUT_DIR},${OUTPUT_DIR} \
  clair3_latest.sif \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \                       ## {ont,hifi,ilmn}
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR}
```

#### GPU (NVIDIA CUDA on Linux)

**Requirements**

- NVIDIA driver ≥ 530.30.02.
- Singularity (or Apptainer) with `--nv` support.

```bash
singularity pull docker://hkubal/clair3:gpu

singularity exec --nv --cleanenv --env TMPDIR=/tmp \
  -B ${INPUT_DIR},${OUTPUT_DIR} \
  clair3_gpu.sif \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \                       ## {ont,hifi,ilmn}
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR} \
    --use_gpu
```

**Notes**

- `--nv` injects the host NVIDIA driver and libraries into the container (equivalent of Docker's `--gpus all`); no NVIDIA Container Toolkit needed.
- `--cleanenv --env TMPDIR=/tmp` avoids `parallel` failing when the host `TMPDIR` points to a path not visible inside the container.
- If the image does not work on your setup, fall back to [Step-by-step (Option 4)](#option-4-step-by-step-conda).

### Option 3. Bioconda

Clair3 is available on [Bioconda](https://bioconda.github.io/recipes/clair3/README.html). The recipe bundles PyPy, samtools, parallel, whatshap, LongPhase, and the pre-trained models under `${CONDA_PREFIX}/bin/models/`. See [bioconda-recipes#64260](https://github.com/bioconda/bioconda-recipes/pull/64260) for the v2 (PyTorch) recipe.

```bash
mamba create -n clair3 -c conda-forge -c bioconda -y clair3
mamba activate clair3

MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

run_clair3.sh \
  --bam_fn=input.bam \
  --ref_fn=ref.fa \
  --threads=${THREADS} \
  --platform=ont \                 ## {ont,hifi,ilmn}
  --model_path=${CONDA_PREFIX}/bin/models/${MODEL_NAME} \
  --output=${OUTPUT_DIR}
```

> **Note.** The Bioconda package ships a CPU-only PyTorch build. For NVIDIA GPU or Apple Silicon, use [Step-by-step (Option 4)](#option-4-step-by-step-conda).

### Option 4. Step-by-step (Conda)

Install Mamba or Conda from [miniforge](https://github.com/conda-forge/miniforge) (Mamba is much faster).

**Step 1 — Create and activate the environment**

```bash
mamba create -n clair3_v2 -c conda-forge -c bioconda -y \
  python=3.11 samtools whatshap parallel \
  zstd xz zlib bzip2 automake make gcc gxx curl pigz
mamba activate clair3_v2
pip install uv
```

**Step 2 — Install PyTorch**

Pick the right build for your system from the [PyTorch website](https://pytorch.org/get-started/locally/).

```bash
# Example: NVIDIA CUDA 13.0
uv pip install torch torchvision --index-url https://download.pytorch.org/whl/cu130

# Or: AMD Instinct (ROCm) -- do NOT use this conda flow; install PyTorch for your GPU arch
#      (torch[device-gfxNNN], default gfx950) from TheRock into a venv (Python 3.11+).
#      See docs/gpu_quick_start.md, "Option 5. AMD Instinct (ROCm): build from source".

# Or: CPU only
uv pip install torch torchvision --index-url https://download.pytorch.org/whl/cpu
```

**Step 3 — Clone Clair3**

```bash
cd ${HOME}
git clone https://github.com/HKU-BAL/Clair3.git
cd Clair3
export CLAIR3_PATH=$(pwd)
```

**Step 4 — Install Python deps and build C sources**

```bash
uv pip install numpy h5py hdf5plugin numexpr tqdm cffi torchmetrics
make PREFIX=${CONDA_PREFIX}
```

> `make` compiles samtools/htslib, LongPhase, and the Clair3 C shared library (`libclair3.so`) used for fast pileup and full-alignment tensor generation.

**Step 5 — Install PyPy3.11** (speeds up preprocessing)

```bash
wget https://downloads.python.org/pypy/pypy3.11-v7.3.20-linux64.tar.bz2
tar -xjf pypy3.11-v7.3.20-linux64.tar.bz2 && rm pypy3.11-v7.3.20-linux64.tar.bz2

ln -s $(pwd)/pypy3.11-v7.3.20-linux64/bin/pypy3 ${CONDA_PREFIX}/bin/pypy3
ln -s $(pwd)/pypy3.11-v7.3.20-linux64/bin/pypy3 ${CONDA_PREFIX}/bin/pypy

pypy3 -m ensurepip
pypy3 -m pip install mpmath==1.2.1
```

**Step 6 — (Optional) Download pre-trained models**

```bash
cd ${CLAIR3_PATH}
mkdir -p models
wget -r -np -nH --cut-dirs=2 -R "index.html*" -P ./models \
  https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/
```

Individual models can also be grabbed from [the model index](https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/).

**Step 7 — Run Clair3**

```bash
MODEL_NAME=r1041_e82_400bps_sup_v500
${CLAIR3_PATH}/run_clair3.sh \
  --bam_fn=input.bam \
  --ref_fn=ref.fa \
  --threads=${THREADS} \
  --platform=ont \
  --model_path=${CLAIR3_PATH}/models/${MODEL_NAME} \
  --output=${OUTPUT_DIR}
```

> `python3 ${CLAIR3_PATH}/run_clair3.py` accepts the same arguments and can be used interchangeably.

---

## Pre-trained Models

> **Important: v1 TensorFlow models are not compatible with Clair3 v2** (including the TF models ONT provides via Rerio). Convert your own with the [Model Migration Guide](docs/model_migration_guide.md), or use the pre-converted models below.

**Download:**

- HKU-provided: <https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/>
- Converted ONT Rerio: <https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/>

**Bundled locations:** `/opt/models/` (Docker) · `${CONDA_PREFIX}/bin/models/` (Bioconda).

### HKU-provided models

Listed at <https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/>.

| Model | Platform | `--platform` | Training samples / Notes | Bioconda | Docker |
| --- | --- | :-: | --- | :-: | :-: |
| **`r1041_e82_400bps_hac_v600_with_mv`** *(latest)* | ONT R10.4.1 E8.2 (5 kHz), HAC | `ont` | HG001,2,5 (chr20 excluded) — **signal-aware**, use `--enable_dwell_time` | ✓ | ✓ |
| **`r1041_e82_400bps_hac_v520_with_mv`** *(latest)* | ONT R10.4.1 E8.2 (5 kHz), HAC | `ont` | HG001,2,5 (chr20 excluded) — **signal-aware**, use `--enable_dwell_time` | ✓ | ✓ |
| **`r1041_e82_400bps_sup_v520_with_mv`** *(latest)* | ONT R10.4.1 E8.2 (5 kHz), SUP | `ont` | HG001,2,5 (chr20 excluded) — **signal-aware**, use `--enable_dwell_time` | ✓ | ✓ |
| `r1041_e82_400bps_sup_v430_bacteria_finetuned` | ONT R10.4.1 | `ont` | Fine-tuned on 12 [bacterial genomes](https://elifesciences.org/reviewed-preprints/98300) | ✓ | ✓ |
| `r941_prom_sup_g5014` | ONT R9.4.1, Guppy5 SUP | `ont` | HG002,4,5; also usable on HAC reads ([benchmarks](docs/guppy5_20220113.md)) | ✓ | ✓ |
| `r941_prom_hac_g360+g422` | ONT R9.4.1, Guppy3/4 HAC | `ont` | HG001,2,4,5 | ✓ | ✓ |
| `hifi_revio` | PacBio HiFi Revio | `hifi` | HG002,4 | ✓ | ✓ |
| `hifi_sequel2` | PacBio HiFi Sequel II | `hifi` | HG001,2,4,5 | ✓ | ✓ |
| `ilmn` | Illumina | `ilmn` | HG001,2,4,5 | ✓ | ✓ |

> **Recommendation for modern ONT R10.4.1 data:** when your BAM has Dorado `mv` tags, use the dwell-time model (`..._with_mv`) for the best accuracy; otherwise, use an ONT-trained model below.

### ONT-provided models (bundled)

> ONT's models are fine-tuned to specific chemistries / basecallers and **typically outperform the HKU baselines** — we recommend using them for best results. Official PyTorch distributions from ONT are in progress; in the meantime, use the [converted Rerio models](#converted-rerio-models) below.

The following ONT-trained models are bundled in **both** the Clair3 Docker image and the Bioconda package. Since v2.0.2 the full set below — including the Dorado v5.2.0 and v6.0.0 models — ships in both, re-packaged into a single archive:

| Model | Chemistry | Dorado model | Bioconda | Docker |
| --- | --- | --- | :-: | :-: |
| `r1041_e82_400bps_hac_v600` *(latest)* | R10.4.1 E8.2 (5 kHz) | v6.0.0 HAC | ✓ | ✓ |
| `r1041_e82_400bps_sup_v520` *(latest)* | R10.4.1 E8.2 (5 kHz) | v5.2.0 SUP | ✓ | ✓ |
| `r1041_e82_400bps_hac_v520` | R10.4.1 E8.2 (5 kHz) | v5.2.0 HAC | ✓ | ✓ |
| `r1041_e82_400bps_sup_v500` | R10.4.1 E8.2 (5 kHz) | v5.0.0 SUP | ✓ | ✓ |
| `r1041_e82_400bps_hac_v500` | R10.4.1 E8.2 (5 kHz) | v5.0.0 HAC | ✓ | ✓ |
| `r1041_e82_400bps_sup_v410` | R10.4.1 E8.2 (4 kHz) | v4.1.0 SUP | ✓ | ✓ |
| `r1041_e82_400bps_hac_v410` | R10.4.1 E8.2 (4 kHz) | v4.1.0 HAC | ✓ | ✓ |

> Only recent R10.4.1 E8.2 models are bundled here. For other chemistries or basecaller versions, download from the [Converted Rerio models](#converted-rerio-models) catalog below.

### Converted Rerio models

The full ONT [Rerio](https://github.com/nanoporetech/rerio) catalog converted to PyTorch for Clair3 v2 is available at <https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/>. A selection of recent R10.4.1 E8.2 (5 kHz) models is listed below.

| Model | Chemistry | Dorado model |
| --- | --- | --- |
| `r1041_e82_400bps_hac_v600` *(latest)* | R10.4.1 E8.2 (5 kHz) | v6.0.0 HAC |
| `r1041_e82_400bps_sup_v520` *(latest)* | R10.4.1 E8.2 (5 kHz) | v5.2.0 SUP |
| `r1041_e82_400bps_hac_v520` | R10.4.1 E8.2 (5 kHz) | v5.2.0 HAC |
| `r1041_e82_400bps_sup_v500` | R10.4.1 E8.2 (5 kHz) | v5.0.0 SUP |
| `r1041_e82_400bps_hac_v500` | R10.4.1 E8.2 (5 kHz) | v5.0.0 HAC |
| `r1041_e82_400bps_sup_v430` | R10.4.1 E8.2 (5 kHz) | v4.3.0 SUP |
| `r1041_e82_400bps_hac_v430` | R10.4.1 E8.2 (5 kHz) | v4.3.0 HAC |
| `r1041_e82_400bps_sup_v410` | R10.4.1 E8.2 (4 kHz) | v4.1.0 SUP |
| `r1041_e82_400bps_hac_v410` | R10.4.1 E8.2 (4 kHz) | v4.1.0 HAC |

For other chemistries and basecaller versions (R10.4.1 E8.2 260 bps, R10.4 E8.1, earlier Guppy `g6xx` / `g5015`, v4.0.0 / v4.2.0), browse the full [model directory](https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/) and pick the one matching your chemistry and basecaller (Dorado / Guppy) version.

### Community-contributed models

The models below are contributed by Clair3 community users and hosted for convenience; see each model's related documents for details and limitations.

| Model | Organism | Chemistry | `--platform` | Licence / archive |
| --- | --- | --- | :-: | --- |
| `r1041_e82_400bps_sup_v430_moryzae_finetuned` | *Pyricularia oryzae* (rice blast fungus; haploid, ~42 Mb) | **R9.4.1** (Guppy 3–4) | `ont` | BSD 3-Clause — [doi:10.5281/zenodo.25050397](https://doi.org/10.5281/zenodo.25050397) (TensorFlow for v1, PyTorch for v2) |

> **`moryzae`**: fine-tuned from `r1041_e82_400bps_sup_v430_bacteria_finetuned`, and it
> inherits `r1041` from that base model — but it was trained and evaluated on **R9.4.1-era
> reads and is not validated on R10.4.1 data**. Against the chemistry-matched
> `r941_prom_hac_g360+g422` on a held-out isolate it improves indel F1 to 0.813 from 0.754
> through precision, with no change in SNP accuracy, and the two are indistinguishable once
> low-complexity sequence is included. Details, limitations and the label-quality method:
> [Fine-tuning Clair3 for a haploid fungus](docs/fine-tuning_Clair3_for_a_haploid_fungus.md).

---

## Quick Demo

- **ONT with dwelling time** — [ONT Dwelling Time Quick Demo](docs/quick_demo/ont_mv_quick_demo.md)
- **Oxford Nanopore (ONT)** — [ONT Quick Demo](docs/quick_demo/ont_quick_demo.md)
- **PacBio HiFi** — [PacBio HiFi Quick Demo](docs/quick_demo/pacbio_hifi_quick_demo.md)
- **Illumina NGS** — [Illumina Quick Demo](docs/quick_demo/illumina_quick_demo.md)

---

## Usage

### General usage

> **Caution:** Use `=value` for all parameters, e.g. `--bed_fn=fn.bed` (not `--bed_fn fn.bed`).

```bash
./run_clair3.sh \
  --bam_fn=${BAM} \
  --ref_fn=${REF} \
  --threads=${THREADS} \
  --platform=ont \                 ## {ont,hifi,ilmn}
  --model_path=${MODEL_PREFIX} \
  --output=${OUTPUT_DIR} \
  --include_all_ctgs               ## required for non-human species
```

Outputs:

| File | Description |
| --- | --- |
| `${OUTPUT_DIR}/pileup.vcf.gz` | Pileup model calls |
| `${OUTPUT_DIR}/full_alignment.vcf.gz` | Full-alignment model calls |
| `${OUTPUT_DIR}/merge_output.vcf.gz` | **Final Clair3 output** |

By default, variants are called on `chr{1..22,X,Y}` and `{1..22,X,Y}`. Override with `--include_all_ctgs`, `--ctg_name`, or `--bed_fn`.

> `python3 run_clair3.py` is interchangeable with `./run_clair3.sh`.

### Options

**Required**

```
-b, --bam_fn=FILE         Indexed BAM input.
-f, --ref_fn=FILE         Indexed FASTA reference.
-m, --model_path=STR      Folder containing pileup.pt and full_alignment.pt.
-t, --threads=INT         Max threads. Each chunk uses 4; ceil(threads/4)*3 chunks run in parallel.
-p, --platform=STR        {ont,hifi,ilmn}
-o, --output=PATH         VCF/GVCF output directory.
```

**Common options**

```
    --bed_fn=FILE                     Call variants only in these BED regions.
    --vcf_fn=FILE                     Candidate sites VCF; only call at these sites.
    --ctg_name=STR                    Sequence(s) to process.
    --sample_name=STR                 Sample name in the output VCF.
    --qual=INT                        Variants with QUAL > $qual are PASS, else LowQual.
    --chunk_size=INT                  Chunk size for parallel processing. Default: 5000000.
    --pileup_only                     Pileup model only. Default: disable.
    --print_ref_calls                 Include 0/0 calls in the VCF. Default: disable.
    --include_all_ctgs                Call on all contigs. Default: chr{1..22,X,Y}.
    --gvcf                            Emit GVCF. Default: disable.
    --remove_intermediate_dir         Drop intermediate files when no longer needed.
```

**Output representation**

```
    --merge_adjacent_snps_into_mnp    Merge adjacent SNPs on the same haplotype into MNP records. Default: disable.
    --force_merging_unphased_snps_into_mnp
                                      Also merge unphased heterozygous calls (asserts they are cis).
```

**GPU / signal-aware**

```
    --use_gpu                         Enable GPU-accelerated calling.
    --device=STR                      GPU device(s), e.g. 'cuda:0' or 'cuda:0,1'. Default: all visible GPUs.
    --enable_dwell_time               Signal-aware calling via Dorado mv tags (ONT only; C impl required).
```

**Phasing**

```
    --use_whatshap_for_intermediate_phasing      Default: enable.
    --use_longphase_for_intermediate_phasing     Default: disable.
    --use_whatshap_for_final_output_phasing      Default: disable.
    --use_longphase_for_final_output_phasing     Default: disable.
    --use_whatshap_for_final_output_haplotagging Default: disable.
    --enable_phasing                             Alias of --use_whatshap_for_final_output_phasing (legacy).
    --longphase_for_phasing                      Alias of --use_longphase_for_intermediate_phasing (legacy).
```

**External binaries**

```
    --samtools=STR     samtools >= 1.10
    --python=STR       python3 >= 3.6
    --pypy=STR         pypy3 >= 3.6
    --parallel=STR     parallel >= 20191122
    --whatshap=STR     whatshap >= 1.0
    --longphase=STR    longphase >= 1.0
```

**Experimental / advanced**

```
    --snp_min_af=FLOAT        Min SNP AF. Default: ont/hifi/ilmn = 0.08.
    --indel_min_af=FLOAT      Min indel AF. Default: ont=0.15, hifi/ilmn=0.08.
    --var_pct_full=FLOAT      Pct of low-quality 0/1 and 1/1 pileup calls rerun in full-alignment. Default: 0.3.
    --ref_pct_full=FLOAT      Pct of low-quality 0/0 pileup calls rerun in full-alignment. Default: 0.3 (ilmn/hifi), 0.1 (ont).
    --var_pct_phasing=FLOAT   Pct of high-quality 0/1 pileup variants used for WhatsHap phasing. Default: 0.8 (ont guppy5), 0.7 (others).
    --pileup_model_prefix=STR Pileup model prefix. Default: pileup.
    --fa_model_prefix=STR     Full-alignment model prefix. Default: full_alignment.
    --min_mq=INT              Filter reads with MAPQ < $min_mq. Default: 5.
    --min_coverage=INT        Min coverage to call a variant. Default: 2.
    --min_contig_size=INT     Skip contigs smaller than $min_contig_size. Default: 0.
    --fast_mode               Skip candidates with AF <= 0.15.
    --haploid_precise         Haploid: only 1/1 is a variant.
    --haploid_sensitive       Haploid: 0/1 and 1/1 are variants.
    --no_phasing_for_fa       Skip WhatsHap phasing in full-alignment calling.
    --call_snp_only           Skip indels.
    --enable_long_indel       Call indels > 50 bp.
    --keep_iupac_bases        Keep IUPAC bases (default: convert to N).
    --base_err=FLOAT          Estimated base error rate for GVCF. Default: 0.001.
    --gq_bin_size=INT         GQ bin size for non-variant merging in GVCF. Default: 5.
    --enable_variant_calling_at_sequence_head_and_tail
                              Call in the first/last 16 bp of a sequence (amplicon-friendly).
    --output_all_contigs_in_gvcf_header
                              List all contigs in the GVCF header.
    --disable_c_impl          Disable C implementation for tensor creation (default: enable).
```

### Examples

#### Call variants on selected chromosomes

```bash
CONTIGS_LIST="[YOUR_CONTIGS_LIST]"     # e.g "chr21" or "chr21,chr22"

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:latest \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR} \
    --ctg_name=${CONTIGS_LIST}
```

#### Call variants at known sites

```bash
KNOWN_VARIANTS_VCF="[YOUR_VCF_PATH]"   # e.g. /home/user1/known_variants.vcf.gz

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:latest \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR} \
    --vcf_fn=${KNOWN_VARIANTS_VCF}
```

#### Call variants in BED regions

> A BED file is recommended over point coordinates.

```bash
# Build a BED (0-based, "ctg start end") if needed
echo -e "${CONTIGS}\t${START_POS}\t${END_POS}" > /home/user1/tmp.bed

BED_FILE_PATH="[YOUR_BED_FILE]"        # e.g. /home/user1/tmp.bed

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:latest \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR} \
    --bed_fn=${BED_FILE_PATH}
```

#### Call variants in non-diploid organisms (haploid)

```bash
docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:latest \
  /opt/bin/run_clair3.sh \
    --bam_fn=${INPUT_DIR}/input.bam \
    --ref_fn=${INPUT_DIR}/ref.fa \
    --threads=${THREADS} \
    --platform=ont \
    --model_path=/opt/models/${MODEL_NAME} \
    --output=${OUTPUT_DIR} \
    --no_phasing_for_fa \                      ## disable FA phasing
    --include_all_ctgs \                       ## call on all contigs
    --haploid_precise \                        ## or --haploid_sensitive
    --enable_variant_calling_at_sequence_head_and_tail
```

#### Report adjacent SNPs as MNPs

See [Convert consecutive SNPs into MNP](#convert-consecutive-snps-into-mnp) under Post-processing scripts for the recommended command, output files, and downstream guidance.

---

## Advanced Topics

### Dwelling Time Feature

Clair3 v2.0 introduces **signal-aware variant calling** for Oxford Nanopore data. Dwell time (signal duration per base) extracted from BAM `mv` tags is used as an additional input channel to the full-alignment model, improving accuracy.

```bash
./run_clair3.sh \
  --bam_fn=input.bam \
  --ref_fn=ref.fa \
  --threads=8 \
  --platform=ont \
  --model_path=${MODEL_PATH} \
  --output=${OUTPUT_DIR} \
  --enable_dwell_time
```

**Requirements**

- BAM must contain `mv` (move-table) tags from Dorado with `--emit-moves`.
- `--platform=ont`.
- C implementation must be enabled (default; do **not** pass `--disable_c_impl`).

See [Dwelling Time Feature](docs/dwelling_time.md) (full guide incl. training) and the [ONT Dwelling Time Quick Demo](docs/quick_demo/ont_mv_quick_demo.md).

### Dealing with amplicon data

- Use `--enable_variant_calling_at_sequence_head_and_tail`.
- If coverage is excessively high: set `--var_pct_full=1` and `--ref_pct_full=1`.
  - Human: also set `--var_pct_phasing=1`.
  - Non-human: add `--no_phasing_for_fa`.
- Context: discussions [#160](https://github.com/HKU-BAL/Clair3/issues/160#issuecomment-1396743261), [#240](https://github.com/HKU-BAL/Clair3/issues/240).

### Postprocessing scripts

#### `SwitchZygosityBasedOnSVCalls`

Given a Clair3 VCF and a Sniffle2 SV VCF, this module re-labels Clair3 SNPs from homozygous to heterozygous when both:

1. AF ≤ 0.7, and
2. the ±16 bp flanking region falls inside one or more SV deletions.

Two INFO tags are added: `SVBASEDHET` and `ORG_CLAIR3_SCORE` (original QUAL). The new QUAL becomes the top QUAL among overlapping deletions. Inspired by Philipp Rescheneder (ONT).

```bash
pypy3 ${CLAIR3_PATH}/clair3.py SwitchZygosityBasedOnSVCalls \
  --bam_fn input.bam \
  --clair3_vcf_input clair3_input.vcf.gz \
  --sv_vcf_input sniffle2.vcf.gz \
  --vcf_output output.vcf \
  --threads 8
```

#### `Convert consecutive SNPs into MNP`

Clair3 calls each candidate position independently. When a substitution spans several adjacent
bases on one haplotype, it is written as a run of consecutive SNVs, while ClinVar and
haplotype-based callers (DRAGEN, GATK HaplotypeCaller) often use a single **MNP**
(multi-nucleotide polymorphism) or delins record. Although the two representations describe the same
haplotype, they could cause matching problems in downstream tasks: ClinVar represents a multi-base substitution as one `delins`/MNP record,
so matching adjacent SNVs one by one would miss those entries.

Therefore, Clair3 now provides an optional post-processing step to convert consecutive SNVs into MNP records. It changes the representation only.

##### How to run

1. As part of the main workflow (recommended combination, with `--enable_phasing`):

```bash
run_clair3.sh \
  --bam_fn ... --ref_fn ... --model_path ... --output ... \
  --enable_phasing \
  --merge_adjacent_snps_into_mnp
```

`--enable_phasing` is recommended because the merging only combines calls whose cis/trans
orientation is known. Without final-output phasing, heterozygous adjacent SNVs are unphased and
left untouched, so only homozygous-alt runs merge; with phasing, phased cis runs can be merged
safely as well (on HG003 with Clair3 v1.0.11 this raised the safe merge count from 23,063 to 57,833).

2. For an existing VCF:

```bash
python3 ${CLAIR3_PATH}/clair3.py MergeAdjacentSNPsAsMNP \
  --vcf_fn merge_output.vcf.gz \
  --output_fn merge_output.mnp.vcf \
  --mapping_fn merge_output.mnp_list.tsv
```

Only unambiguously cis calls are merged (haploid, homozygous-alt, or phased cis sharing the same
`PS`); unphased heterozygous calls require `--force_merging_unphased_snps_into_mnp`. Both this step and final-output phasing
are **off by default**.

Main workflow outputs:

- `merge_output.vcf.gz` — the MNP representation;
- `merge_output.before_merging_snps_into_mnp.vcf.gz` — the original Clair3 VCF;
- `merge_output.mnp_list.tsv` — mapping from each MNP back to its SNPs;

With the standalone script, the merged output is written to `--output_fn` (e.g.
`merge_output.mnp.vcf.gz`); the input VCF is left unchanged, and the mapping file is written only
when `--mapping_fn` is given.

> **Note:** Merged loci no longer have per-SNV records. If the downstream task focuses on
> SNV-only matching or annotation (ClinVar SNV entries, gnomAD frequencies, legacy tools,
> QC/IGV), use the original VCF rather than the merged VCF. The merged VCF is intended for
> MNP/delins-aware downstream (ClinVar delins/MNP entries, HGVS, joint codon consequences);
> `merge_output.mnp_list.tsv` links the two views.

##### Example: HG003 Sample

On the HG003 sample (Clair3 output, PacBio HiFi 30×, 5,342,447 records, phased with WhatsHap),
the safe merge produced **57,833 MNP records**, absorbing **121,595 SNPs**
and reducing the VCF by 63,762 records. Structural checks confirm that the haplotype is
identical before and after.

For ClinVar matching:

- ClinVar contains 12,716 true MNPs of 2–10 bp; HG003 carries 42 of them (all constituent ALT
  bases present), of which 37 have a consistent genotype (22 homozygous, 15 phased cis; other 5 with
  mixed genotypes were excluded).
- Before merging, 0/37 of these loci matched the ClinVar MNP record exactly; after merging,
  37/37 (100%) matched.
- All 37 received the corresponding ClinVar ID in an annotation test. Merging also removed 689
  per-SNV ClinVar IDs at merged loci (62 replaced by 31 MNP IDs; 627 without an MNP replacement),
  which is why the original VCF is kept for per-SNV use.

##### Validation against HPRC2

MNP alleles can also be checked against the HPRC2 pangenome catalog (pantree VCF,
`VT=MNP`, 233 samples). HG003 is not one of the HPRC2 samples, so this is an
**allele-presence** check, not a sample-level truth comparison: of 54,709 HG003 MNPs
(Clair3 v2.0.6), **27,084 (49.5%)** occur as the same MNP allele in at least one HPRC2
sample. See [MNP representation](docs/mnp_representation.md#checking-mnp-alleles-against-hprc2)
for details.

See [MNP representation](docs/mnp_representation.md) for field semantics, the mapping file, and
`--force_merging_unphased_snps_into_mnp` usage.

---

## Reference

### Folder Structure and Submodules

> All submodules accept `-h` / `--help`.

**`clair3/`** — not pypy-compatible, run with python.

| Submodule | Description |
| --- | --- |
| `CallVariants` | Call variants from a trained model and candidate tensors. |
| `CallVarBam` | Call variants from a trained model and a BAM. |
| `Train` | Train a model with AdamW (PyTorch). DDP via `torchrun`. Initial LR `1e-3` with warm-up. Takes tensor binaries from `Tensor2Bin`. |

**`preprocess/`** — pypy-compatible unless noted.

| Submodule | Description |
| --- | --- |
| `CheckEnvs` | Validate inputs/environment; preprocess BED; `--chunk_size` sets per-job chunk size. |
| `CreateTensorPileup` | Generate pileup tensors for training/calling. |
| `CreateTensorFullAlignment` | Generate phased full-alignment tensors. |
| `GetTruth` | Extract variants from a truth VCF (reference FASTA required if ALT contains `*`). |
| `MergeVcf` | Merge pileup and full-alignment VCF/GVCF. |
| `RealignReads` | Local read realignment (Illumina). |
| `SelectCandidates` | Select pileup candidates for full-alignment calling. |
| `SelectHetSnp` | Select heterozygous-SNP candidates for WhatsHap phasing. |
| `SelectQual` | Select a quality cutoff from pileup results; variants below it go to phasing + full-alignment. |
| `SortVcf` | Sort a VCF file. |
| `SplitExtendBed` | Split BED by contig; extend by 33 bp for variant calling. |
| `UnifyRepresentation` | Representation unification between candidates and truth. |
| `MergeBin` | Merge tensor binaries. |
| `CreateTrainingTensor` | Create training tensor binaries (pileup or full-alignment). |
| `Tensor2Bin` | Combine variant/non-variant tensors into a `blosc:lz4hc` binary (**not pypy-compatible**; ~10–15 GB training memory). |

### Training Data

Pileup and full-alignment models were trained on four GIAB samples (HG001, HG002, HG004, HG005), excluding HG003. On ONT, a second model trained on HG001–3, 5 excluded HG004. Chr20 was excluded from all training (chr1–19, 21, 22 only).

| Platform | Reference | Aligner | Training samples |
| --- | --- | --- | --- |
| ONT | GRCh38_no_alt | minimap2 | HG001,2,(3\|4),5 |
| PacBio HiFi Sequel II | GRCh38_no_alt | pbmm2 | HG001,2,4,5 |
| PacBio HiFi Revio | GRCh38_no_alt | pbmm2 | HG002,4 |
| Illumina | GRCh38 | BWA-MEM / NovoAlign | HG001,2,4,5 |

Full details and download links: [Training Data](docs/training_data.md).

### VCF/GVCF Output Formats

Clair3 uses **VCF 4.2**. Extra INFO tags distinguish call source:

- `P` — called by the pileup model.
- `F` — called by the full-alignment model.

Each emitted record also reports per-strand A/C/G/T base counts at the record position in the input BAM:

- `FAU`, `FCU`, `FGU`, `FTU` — count of A, C, G, T on the forward strand.
- `RAU`, `RCU`, `RGU`, `RTU` — count of A, C, G, T on the reverse strand.

The counts are raw A/C/G/T base observations from the reads Clair3 used at that position, with forward/reverse defined by the read alignment strand. They do not change calling decisions and are intended for downstream filtering or re-examining RefCall records. Their sum need not equal `DP` or `AD`: `DP` also counts reads with a deletion/gap spanning the position (and ambiguous bases), while the `AD` reference value excludes reads supporting an insertion/deletion at the same site; indel records report counts at the POS anchor base rather than indel-supporting reads split by strand. Pure `<NON_REF>` reference blocks in GVCF output do not carry these fields. See [Allele count INFO fields](docs/allele_count_info.md) for the exact definitions, examples, and rare edge cases.

GVCF output is **GATK-compatible** and passes GATK `ValidateVariants`. Clair3 uses `<NON_REF>` (same as GATK), not DeepVariant's `<*>`. Merge with GLNexus — a caller-specific config is [available for download](http://www.bio8.cs.hku.hk/clair3_trio/config/clair3.yml).

Clair3 calls each candidate position independently, so a substitution spanning several adjacent bases is written as adjacent SNPs. To convert to the MNP/delins representation used by ClinVar and haplotype-based callers, see [MNP representation](docs/mnp_representation.md) (or `--merge_adjacent_snps_into_mnp`).

### Model Training Guides

- [Pileup model training](docs/pileup_training.md)
- [Full-alignment model training](docs/full_alignment_training_r1.md)
- [Representation unification](docs/representation_unification.md)
- [Model migration (TensorFlow → PyTorch)](docs/model_migration_guide.md)

### Visualization

- [Model input visualization](docs/model_input_visualization.md)
- [Representation unification visualization](docs/representation_unification_visualization.md)

---

## Citation

| Paper | Venue | Topic |
| --- | --- | --- |
| Symphonizing pileup and full-alignment for deep learning-based long-read variant calling | [Nature Computational Science](https://rdcu.be/c1TPa) · [bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2021.12.29.474431v2) | Original Clair3 |
| Accelerated long-read variant calling with Clair3 for whole-genome sequencing | [Bioinformatics, 2026](https://doi.org/10.1093/bioinformatics/btag181) | GPU-accelerated Clair3 |
| Leveraging ONT move table values for signal aware variant calling | [Bioinformatics, 2026](https://doi.org/10.1093/bioinformatics/btag376) | ONT `mv`-tag (move-table) signal-aware tuning |
