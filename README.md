<div align="center">
  <a href="https://en.wiktionary.org/wiki/%E7%9C%BC" target="_blank">
    <img src="docs/images/clair3_logo.png" width = "110" height = "90" alt="Clair3">
  </a>
</div>

# Clair3 - Symphonizing pileup and full-alignment for deep learning-based long-read variant calling

[![License](https://img.shields.io/badge/License-BSD%203--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)  [![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/clair3/README.html)

Contact: Ruibang Luo, Zhenxian Zheng, Xian Yu  
Email: rbluo@cs.hku.hk, zxzheng@cs.hku.hk, yuxian@connect.hku.hk

----

## Introduction

Clair3 is a germline small variant caller for long-reads. Clair3 makes the best of two major method categories: pileup calling handles most variant candidates with speed, and full-alignment tackles complicated candidates to maximize precision and recall. Clair3 runs fast and has superior performance, especially at lower coverage. Clair3 is simple and modular for easy deployment and integration.

The `clair3-rust` branch implements calling, training, checkpoint conversion, and metrics natively in Rust. CPU is the default; MPS and CUDA are optional. It tracks upstream `main`, including sex-chromosome-aware calling. Use the [Rust installation guide](docs/rust_installation.md) for this branch rather than assuming that a published image contains the rewrite.

Clair3 is the 3<sup>rd</sup> generation of [Clair](https://github.com/HKU-BAL/Clair) (the 2<sup>nd</sup>) and [Clairvoyante](https://github.com/aquaskyline/Clairvoyante) (the 1<sup>st</sup>).

Clair3 is published at [Nature Computational Science](https://rdcu.be/c1TPa), and available as a preprint at [bioRxiv](https://www.biorxiv.org/content/10.1101/2021.12.29.474431v2).

For germline variant calling using **long-read RNA-seq** samples, please try [Clair3-RNA](https://github.com/HKU-BAL/Clair3-RNA).

For somatic variant calling using **paired tumor/normal** samples, please try [ClairS](https://github.com/HKU-BAL/ClairS).

For somatic variant calling using **tumor-only** samples, please try [ClairS-TO](https://github.com/HKU-BAL/ClairS-TO).

----

## Contents

* [Introduction](#introduction)
* [Latest Updates](#latest-updates)
* [Pre-trained Models](#pre-trained-models)
  * [Guppy5,6 Model](docs/guppy5_20220113.md)
  * [R10.4 with the Kit 12 chemistry (Q20) Models](#ont-provided-models)
  * [Guppy3,4 Model](#pre-trained-models)
  * [Guppy2 Model](docs/guppy2.md)
* [What's New in Clair3](#whats-new-in-clair3)
* [Installation](#installation)
  + [Option 1. Build an environment with Mamba/Conda](#option-1-build-an-environment-with-mambaconda)
  + [Option 2. Docker image](#option-2-docker-image)
  + [Option 3. Singularity](#option-3-singularity)
* [Quick Demo](#quick-demo)
* [Dwelling Time Feature](#dwelling-time-feature)
* [Usage](#usage)
* [Tips](#tips)
  + [Dealing with amplicon data](#dealing-with-amplicon-data)
* [Postprocessing scripts](#postprocessing-scripts)
  + [SwitchZygosityBasedOnSVCalls module](#switchzygositybasedonsvcalls-module)
* [Folder Structure and Submodule Descriptions](#folder-structure-and-submodule-descriptions)
* [Training Data](docs/training_data.md)
* [VCF/GVCF Output Formats](#vcfgvcf-output-formats)
* [Pileup Model Training](docs/pileup_training.md)
* [Full-Alignment Model Training](docs/full_alignment_training_r1.md)
* [Representation Unification](docs/representation_unification.md)
* [Visualization](docs)
  * [Model Input](docs/model_input_visualization.md)
  * [Representation Unification](docs/representation_unification_visualization.md)

----

## Latest Updates
*v2.0.0 (Feb 9, 2026)* : **A preprint describing the performance of Clair3 v2 is available at [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.02.13.705285v1)** 1. Shifted the deep learning framework from TensorFlow to PyTorch (Caveat: all v1 tensorflow models are incompatible with v2, including those tensorflow models provided in rerio by ONT, we are working with ONT to provide also pytorch models for use with v2, stay tuned. Considering that ONT models are fine-tuned and perform consistently better than the HKU baseline models, please wait until ONT provide v2 models before upgrading to v2.). 2. ONT model now supports signal-aware variant calling using Dorado move tables. Use `--enable_dwell_time` for BAM files with `mv` tags (requires Dorado with `--emit-moves`). See [Dwelling Time Feature](docs/dwelling_time.md) for details. 3. Reimplemented the `run_clair3.sh` workflow in Rust, with shell-compatible launchers; core calling and training do not require Python. 4. Model checkpoint format changed from TensorFlow (`.index`/`.data`) to PyTorch (`.pt`). Pre-trained PyTorch models are available for download.

*v1.2.0 (Aug 1, 2025)* : 1. Clair3 now natively supports GPU on Linux and Apple Silicon. Please refer to the  [GPU quick start guide](docs/gpu_quick_start.md) for usage. Clair3 on GPU runs ~5 times compared CPU. Below is quick speed comparison. 

<div align="center">
    <img src="docs/images/clair3_gpu_benchmark.png" width = "400" alt="Clair3 gpu benchmark">
</div>

*v1.1.2 (Jul 10, 2025)* : 1. Added boundary check where an insertion is immediately followed by a soft-clipping ([#394](https://github.com/HKU-BAL/Clair3/issues/394), co-contributor @[Devon Ryan](https://github.com/dpryan79)) 2. Added exit code checking for all parallel jobs. The pipeline now immediately exits when encountering any job failure ([#392](https://github.com/HKU-BAL/Clair3/issues/392), co-contributor @[Sam Nicholls](https://github.com/SamStudio8)).

*v1.1.1 (May 19, 2025)* : 1. Fixed the malformed VCF header issue that occurred specifically in AWS cloud environments([#380](https://github.com/HKU-BAL/Clair3/issues/380)). 2.Added a Clair3 R10.4.1 model fine-tuned on 12 [bacterial genomes](https://elifesciences.org/reviewed-preprints/98300) with improved variant calling performance for bacterial samples. Performance benchmarks and detailed results are documented in our note ["fine-tuning_Clair3_with_12_bacteria_samples"](docs/fine-tuning_Clair3_with_12_bacteria_samples.pdf), (co-contributor @[William Shropshire](https://github.com/wshropshire)) .

*v1.1.0 (Apri 8, 2025)* : 1. Removed `parallel` version checking ([#377](https://github.com/HKU-BAL/Clair3/issues/377)).

*v1.0.11 (Mar 19, 2025)* : 1. Added the `--enable_variant_calling_at_sequence_head_and_tail` option to enable variant calling at the head and tail 16bp of each sequence. Use with caution because alignments are less reliable in the regions, and there would be insufficient context to be fed to the neural network for reliable calling ([#257
](https://github.com/HKU-BAL/Clair3/issues/257) by @0peterk87 and multiple contributors). 2. Added `--output_all_contigs_in_gvcf_header` to show all contigs IDs in the GVCF header ([#371](https://github.com/HKU-BAL/Clair3/issues/371) by @alexnater), regardless whether a contig is covered at least a read or not. 3. Added a postprocessing script named `AddPairEndAlleleDepth` to add the "PEAD" tag for showing short-read pair-end allele depth (by Dr. Bin Guan from NEI). 4. Fixed AF value format issue in GVCF output that caused problem running `bcftools merge` ([#365](https://github.com/HKU-BAL/Clair3/issues/365) by @jimmykhchiu). 5. Added a workflow to split reads into haplotypes according to phased variants and the do variant calling on single haplotypes. More details are in [here](docs/split_haplotype_into_haploid_calling.md). 6 Added `set -o pipefail` to `run_clair3.sh` so the non-zero returns of any part of the pipeline is now returned on failure ([#368](https://github.com/HKU-BAL/Clair3/issues/368) by @Shians). 7. Updated parameter descriptions for clarity ([#369](https://github.com/HKU-BAL/Clair3/issues/369) by @Shians).

*v1.0.10 (Jul 28, 2024)* : 1. Fixed an out of range bug when outputing GVCF for non-human genome ([#317](https://github.com/HKU-BAL/Clair3/issues/317)). 2. Improve the calling speed when working with targeted amplicon data, Use `—chunk_num=-1` to call variant without splitting genome into chunks ([#306](https://github.com/HKU-BAL/Clair3/issues/306), contributor [Elliot Hallmark](https://github.com/Permafacture)). 3. Updated LongPhase to version 1.7.3 ([#321](https://github.com/HKU-BAL/Clair3/issues/321)).

*v1.0.9 (May 15, 2024)* : 1. Fixed an issue in VCF header([#305](https://github.com/HKU-BAL/Clair3/pull/305) by @[Monica Palafox Roberts](https://github.com/mproberts99)). 2. Updated `DP` FORMAT description in header.

*v1.0.8 (Apr 29, 2024)* : 1. Fixed an issue in VCF output that caused occasional quality score small differences compared to GVCF output. 2. Updated LongPhase to version 1.7.

*v1.0.7 (Apr 7, 2024)* : 1. Added memory guards and test function on full-alignment C implement ([#286](https://github.com/HKU-BAL/Clair3/pull/286) by @[Chris Wright](https://github.com/cjw85)). 2. Increased the maximum mpileup read coverage to 2^20 to adapt high-coverage amplicon data ([#292](https://github.com/HKU-BAL/Clair3/pull/292) by @[Devon Ryan](https://github.com/dpryan79)). 3. Updated LongPhase to version 1.6.

*v1.0.6 (Mar 15, 2024)* : 1. Fixed stack overflow issue when the read coverage is excessively high ([#282](https://github.com/HKU-BAL/Clair3/issues/282) by @[Chris Wright](https://github.com/cjw85), [#265](https://github.com/HKU-BAL/Clair3/issues/265) by @[ymcki](https://github.com/ymcki)). 2. Added reference caching for CRAM input ([#278](https://github.com/HKU-BAL/Clair3/pull/278) by @[Alex Leonard](https://github.com/ASLeonard), [#180](https://github.com/HKU-BAL/Clair3/issues/180) by @[bartcharbon](https://github.com/bartcharbon) and @[SamStudio8](https://github.com/SamStudio8)). 3. Fixed a bug that outputs RefCall calls when no variant is called by full-alignment model ([#271](https://github.com/HKU-BAL/Clair3/issues/271)). 4. Fixed a bug that variants below min coverage were still being called ([#262](https://github.com/HKU-BAL/Clair3/issues/262)). 5. Set `--min_snp_af` and `--min_indel_af` to 0.0 when `--vcf_fn` is provided ([#261](https://github.com/HKU-BAL/Clair3/issues/261)).

*v1.0.5 (Dec 20, 2023)* : 1. Fixed the issue showing wrong multi-allelic AF when read coverage is excessively high ([#241](https://github.com/HKU-BAL/Clair3/issues/241)). 2. Added `--base_err` and `--gq_bin_size` options that can resolve the problem of having excessive GT ./. in GVCF output ([#220](https://github.com/HKU-BAL/Clair3/issues/220)). 3. Modified logs ([#231](https://github.com/HKU-BAL/Clair3/issues/231), [#225](https://github.com/HKU-BAL/Clair3/issues/225))

*v1.0.4 (Jul 11, 2023)* : 1. Added showing command line and reference source in output VCF header. 2. Fixed a bug in showing the AF tag for 1/2 genotypes. 3. Added AD tag output.

*v1.0.3 (Jun 20, 2023)* : 1. Colon ':' is now allowed in reference sequence name ([#203](https://github.com/HKU-BAL/Clair3/issues/203)).

*v1.0.2 (May 22, 2023)* : 1. Added PacBio HiFi Revio model, check [Pre-trained model](#pre-trained-models) for model usage. 2. Fixed a bug that halts the pipeline when there exists too few variant candidates ([#198](https://github.com/HKU-BAL/Clair3/issues/198)).

*v1.0.1 (Apr 24, 2023)* : 1. Bumped up "WhatsHap" version to 1.7, `whatshap haplotag` step is ~15% faster.([#193](https://github.com/HKU-BAL/Clair3/issues/193)). 2. Fixed PL issue when alternative base is N ([#191](https://github.com/HKU-BAL/Clair3/issues/191), contributor @[
Dennis Hendriksen](https://github.com/dennishendriksen)).

*v1.0.0 (Mar 6, 2023)* : 1. Added Clair3 version in VCF header([#141](https://github.com/HKU-BAL/Clair3/issues/141)). 2. Fixed the Numpy int issue using the latest numpy version ([#165](https://github.com/HKU-BAL/Clair3/issues/165), contributor @[Aaron Tyler](https://github.com/AJTDaedalus)). 3. Coverted all IUPAC bases to 'N' in both VCF and GVCF output, use `--keep_iupac_bases` to keep the IUPAC bases ([#153](https://github.com/HKU-BAL/Clair3/issues/153)). 4. Added `--use_longphase_for_intermediate_phasing`, `--use_whatshap_for_intermediate_phasing`, `--use_longphase_for_final_output_phasing`, `--use_whatshap_for_final_output_phasing`, `--use_whatshap_for_final_output_haplotagging` options to support intermediate phasing and final VCF phasing(using WhatsHap or LongPhase) ([#164](https://github.com/HKU-BAL/Clair3/issues/164)). 5. Fixed shell issue in docker host user mode ([#175](https://github.com/HKU-BAL/Clair3/issues/175)).

*v0.1-r12 (Aug 19)* : 1. CRAM input is supported ([#117](https://github.com/HKU-BAL/Clair3/issues/117)). 2. Bumped up dependencies' version to "Python 3.9" ([#96](https://github.com/HKU-BAL/Clair3/issues/96)), "TensorFlow 2.8", "Samtools 1.15.1", "WhatsHap 1.4". 3. VCF DP tag now shows raw coverage for both pileup and full-alignment calls (before r12, sub-sampled coverage was shown for pileup calls if average DP > 144, ([#128](https://github.com/HKU-BAL/Clair3/issues/128)). 4. Fixed Illumina representation unification out-of-range error in training ([#110](https://github.com/HKU-BAL/Clair3/issues/110)). 5. Updated package longphase from v1.0 to v1.3 (on Sept 27th, included in all installation options labeled v0.1-r12).

*v0.1-r11 minor 2 (Apr 16)* : 1. fixed a bug in GVCF output that occasionally caused missing of non-variant positions at chunk boundaries. 2. fixed a bug in GVCF output that consumes too much memory for caching, now GVCF output mode takes amount of memory similar to VCF ([#88](https://github.com/HKU-BAL/Clair3/issues/88)).

*v0.1-r11 (Apr 4)* : 1. Variant calling ~2.5x faster than `v0.1-r10` tested with ONT Q20 data, with feature generation in both pileup and full-alignment now implemented in C (co-contributors @[cjw85](https://github.com/cjw85), @[ftostevin-ont](https://github.com/ftostevin-ont), @[EpiSlim](https://github.com/EpiSlim)). 2. Added the lightning-fast [longphase](https://github.com/twolinin/longphase) as an option for phasing. Enable using `longphase` with option `--longphase_for_phasing`. New option disabled by default to align with the default behavior of the previous versions, but we recommend enable when calling human variants with ≥20x long-reads). 3. Added `--min_coverage` and `--min_mq` options ([#83](https://github.com/HKU-BAL/Clair3/issues/83)). 4. Added `--min_contig_size` option to skip calling variants in short contigs when using genome assembly as input. 4. Reads haplotagging after phasing before full-alignment calling now integrated into full-alignment calling to avoid generating an intermediate BAM file. 5. Supported .`csi` BAM index for large references ([#90](https://github.com/HKU-BAL/Clair3/issues/90)). For more speedup details, please check [Notes on r11](docs/v0.1_r11_speedup.md).

*v0.1-r10 (Jan 13, 2022)* : 1. Added a new ONT Guppy5 model  (`r941_prom_sup_g5014`). Click [here](docs/guppy5_20220113.md) for some benchmarking results. This `sup` model is also applicable to reads called using the `hac` and `fast` mode. The old `r941_prom_sup_g506` model that was fine-tuned from the Guppy3,4 model is obsoleted. 2. Added `--var_pct_phasing` option to control the percentage of top ranked heterozygous pile-up variants used for WhatsHap phasing.

*v0.1-r9 (Dec 1)* : Added the `--enable_long_indel` option to output indel variant calls >50bp ([#64](https://github.com/HKU-BAL/Clair3/issues/64)), Click [here](https://github.com/HKU-BAL/Clair3/blob/main/docs/indel_gt50_performance.md) to see more benchmarking results.

*v0.1-r8 (Nov 11)* : 1. Added the `--enable_phasing` option that adds a step after Clair3 calling to output variants phased by WhatsHap ([#63](https://github.com/HKU-BAL/Clair3/issues/63)). 2. Fixed unexpected program termination on successful runs.

*v0.1-r7 (Oct 18)* : 1. Increased `var_pct_full` in ONT mode from 0.3 to 0.7. Indel F1-score increased ~0.2%, but took ~30 minutes longer to finish calling a ~50x ONT dataset. 2. Expand fall through to next most likely variant if network prediction has insufficient read coverage ([#53](https://github.com/HKU-BAL/Clair3/pull/53) commit 09a7d185, contributor @[ftostevin-ont](https://github.com/ftostevin-ont)), accuracy improved on complex Indels. 3. Streamized pileup and full-alignment training workflows. Reduce diskspace demand in model training ([#55](https://github.com/HKU-BAL/Clair3/pull/55) commit 09a7d185, contributor @[ftostevin-ont](https://github.com/ftostevin-ont)). 4.  Added `mini_epochs` option in Train.py, performance  slightly improved in training a model for ONT Q20 data using mini-epochs([#60](https://github.com/HKU-BAL/Clair3/pull/60), contributor @[ftostevin-ont](https://github.com/ftostevin-ont)). 5. Massively reduced disk space demand when outputting GVCF. Now compressing GVCF intermediate files with lz4, five times smaller with little speed penalty. 6. Added `--remove_intermediate_dir`to remove intermediate files as soon as no longer needed ([#48](https://github.com/HKU-BAL/Clair3/issues/48)). 7. Renamed ONT pre-trained models with [Medaka](https://github.com/nanoporetech/medaka/blob/master/medaka/options.py#L22)'s naming convention. 8. Fixed training data spilling over to validation data ([#57](https://github.com/HKU-BAL/Clair3/issues/57)).

*ONT-provided Models (Sep 23)*: ONT also provides Clair3 models for specific chemistries and basecallers through [Rerio](https://github.com/nanoporetech/rerio).

*v0.1-r6 (Sep 4)* : 1. Reduced memory footprint at the `SortVcf` stage([#45](https://github.com/HKU-BAL/Clair3/issues/45)). 2. Reduced `ulimit -n` (number of files simultaneously opened) requirement ([#45](https://github.com/HKU-BAL/Clair3/issues/45), [#47](https://github.com/HKU-BAL/Clair3/issues/47)). 3. Added Clair3-Illumina package in bioconda([#42](https://github.com/HKU-BAL/Clair3/issues/42)).

*v0.1-r5 (July 19)* : 1. Modified data generator in model training to avoid memory exhaustion and unexpected segmentation fault by Tensorflow (contributor @[ftostevin-ont](https://github.com/ftostevin-ont) ). 2. Simplified dockerfile workflow to reuse container caching (contributor @[amblina](https://github.com/amblina)). 3. Fixed ALT output for reference calls (contributor @[wdecoster](https://github.com/wdecoster)). 4. Fixed a bug in multi-allelic AF computation (AF of [ACGT]Del variants was wrong before r5). 5. Added AD tag to the GVCF output. 6. Added the `--call_snp_only` option to only call SNP only ([#40](https://github.com/HKU-BAL/Clair3/issues/40)). 7. Added pileup and full-alignment output validity check to avoid workflow crashing ([#32](https://github.com/HKU-BAL/Clair3/issues/32), [#38](https://github.com/HKU-BAL/Clair3/issues/38)).

*v0.1-r4 (June 28)* : 1. Install via [bioconda](https://github.com/HKU-BAL/Clair3#option-3--bioconda). 2. Added an ONT Guppy2 model to the images (`ont_guppy2`). Click [here](https://github.com/HKU-BAL/Clair3/blob/main/docs/guppy2.md) for more benchmarking results. **The results show you have to use the Guppy2 model for Guppy2 or earlier data**. 3. Added [google colab notebooks](https://github.com/HKU-BAL/Clair3/blob/main/colab) for quick demo. 4. Fixed a bug when there are too few variant candidates ([#28](https://github.com/HKU-BAL/Clair3/issues/28)).

*v0.1-r3 (June 9)* : 1. Added `ulimit -u` (max user processes) check (lowers the `THREADS` if the resource is insufficient) and automatic retries on failed jobs ([#20](https://github.com/HKU-BAL/Clair3/issues/20), [#23](https://github.com/HKU-BAL/Clair3/issues/23), [#24](https://github.com/HKU-BAL/Clair3/issues/24)). 2. Added an ONT Guppy5 model to the images (`ont_guppy5`). Click [here](docs/guppy5.md) for more benchmarks on the Guppy5 model and data.

*v0.1-r2 (May 23)* : 1. Fixed BED file out of range error ([#12](https://github.com/HKU-BAL/Clair3/issues/12)). 2. Added support for both `.bam.bai` and `.bai` BAM index filename ([#10](https://github.com/HKU-BAL/Clair3/issues/10)). 3. Added some boundary checks on inputs. 4. Added version checks on required packages and utilities. 5. Increased pipeline robusity.

*v0.1-r1 (May 18)* : 1. Support relative path in Conda, but Docker and Singularity still require absolute path ([#5](https://github.com/HKU-BAL/Clair3/issues/5)). 2. Fix `taskset` CPU-core visibility and provide a Singularity image ([#6](https://github.com/HKU-BAL/Clair3/issues/6)).

*v0.1 (May 17, 2021)*: Initial release.

---

## Pre-trained Models

### HKU-provided Models

Download models from [here](https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/) or click on the links below.

In a docker installation, models are in `/opt/models/`. In a bioconda installation, models are in `{CONDA_PREFIX}/bin/models/`.

|           Model name           |  Platform   | Option (`-p/--platform`) |                       Training samples                       | Included in the bioconda package | Included in the docker image |   Date   |
| :----------------------------: | :---------: | :----------------------------------------------------------: | -------------------------------- | :--------------------------: | :------: | :------: |
|      r941_prom_sup_g5014       |     ONT r9.4.1     |     `ont`     |                    HG002,4,5 (Guppy5_sup)                    | Yes                              |             Yes              | 20220112 |
|    r941_prom_hac_g360+g422     |     ONT r9.4.1    | `ont`    |                         HG001,2,4,5                          |                               |                           | 20210517 |
|  r941_prom_hac_g360+g422_1235  |     ONT r9.4.1    | `ont`    |                         HG001,2,3,5                          |                                  |                              | 20210517 |
|       r941_prom_hac_g238       |     ONT r9.4.1    | `ont`    |                         HG001,2,3,4                          |                                  |                           | 20210627 |
| r1041_e82_400bps_sup_v430_bacteria_finetuned | ONT r10.4.1 | `ont` | Fine-tuned on 12 [bacterial genomes](https://elifesciences.org/reviewed-preprints/98300) | | Yes | 20250519 |
| ~~r941_prom_sup_g506~~ |     ONT r9.4.1    |         | Base model: HG001,2,4,5 (Guppy3,4) <br>Fine-tuning data: HG002 (Guppy5_sup) |                                  |                              | 20210609 |
|              hifi_revio              | PacBio HiFi Revio | `hifi` |                         HG002,4                         | Yes                              |             Yes              | 20230522 |
|             hifi_sequel2             | PacBio HiFi Sequel II | `hifi` |                         HG001,2,4,5                          | Yes                              |             Yes              | 20210517 |
| ilmn | Illumina | `ilmn` | HG001,2,4,5 | Yes | Yes | 20210517 |
| r1041_e82_400bps_hac_with_mv | ONT R10.4.1 E8.2 (5kHz) | `ont` | HG001,2,5 (chr20 excluded), `--enable_dwell_time` | | Yes | 20260206 |

### ONT-provided Models

*Caveat: all v1 tensorflow models are incompatible with v2, including those tensorflow models provided in rerio by ONT, we are working with ONT to provide also pytorch models for use with v2, stay tuned. Considering that ONT models are fine-tuned and perform consistently better than the HKU baseline models, please wait until ONT provide v2 models before upgrading to v2.*

ONT provides models for some latest or specific chemistries and basecallers (including both Guppy and Dorado) through [Rerio](https://github.com/nanoporetech/rerio). These models are tested and supported by the ONT developers.

We have also added the latest version of ONT-provided models in Docker and Bioconda since v1.1.1:

|        Model name         |        Chemistry        | Dorado basecaller model | Option (`-p/--platform`) | Training samples           | Included in the bioconda package | Included in the docker image |
| :-----------------------: | :---------------------: | ----------------------- | :----------------------: | -------------------------- | :------------------------------: | :--------------------------: |
| r1041_e82_400bps_sup_v500 | ONT R10.4.1 E8.2 (5kHz) | v5.0.0 SUP              |          `ont`           | Trained by ONT EPI2ME Lab  |               Yes                |             Yes              |
| r1041_e82_400bps_hac_v500 |   R10.4.1 E8.2 (5kHz)   | v5.0.0 HAC              |          `ont`           | Trained by ONT  EPI2ME Lab |                                  |             Yes              |
| r1041_e82_400bps_sup_v410 |   R10.4.1 E8.2 (4kHz)   | v4.1.0 SUP              |          `ont`           | Trained by ONT  EPI2ME Lab |               Yes                |             Yes              |
| r1041_e82_400bps_hac_v410 |   R10.4.1 E8.2 (4kHz)   | v4.1.0 HAC              |          `ont`           | Trained by ONT  EPI2ME Lab |                                  |             Yes              |


----

## What's New in Clair3

* **New Architecture.** Clair3 integrates both pileup  (summarized alignment statistics) model and full-alignment model for variant calling. While a pileup model determines the result of a majority of variant candidates, candidates with uncertain results are further processed with a more computational-intensive haplotype-resolved full-alignment model.  
* **Improved Performance.** Using HG003 85-fold coverage ONT data from PrecisionFDA for benchmarking, Clair3 achieved 99.69% SNP F1-score and 80.58% Indel F1-score. Compare to Clair, Clair3 reduced SNP errors by **~78%**,  and Indel errors by **~48%**.  
* **High Efficiency.** Using 36 CPU cores,
  * Clair3 takes ~8 hours to process 50-fold WGS ONT data (~4x faster than PEPPER (r0.4) and ~14x faster than Medaka (v1.3.2)). Memory consumption of Clair3 is capped at 1 GB per CPU thread,  which is roughly five times lower than Clair. 
  * Clair3 takes ~2 hours to process 35-fold WGS PacBio HiFi data (13x faster than DeepVariant (v1.1.0)).
* **Using data from newer basecallers.**  Clair3 models were trained using data from Guppy version 3.6.0 and 4.2.2, please check [Training Data](docs/training_data.md) for details and links.  
* **GVCF Support.**  Clair3 can output GVCF using the ```--gvcf``` option, enabling downstream joint-sample genotyping and cohort merging. 

----

## Quick Demo

*   Clair3-Rust installation checks and a small end-to-end fixture, see [Quick-testing Clair3-Rust](docs/rust_quick_test.md).
*   For the bounded native model-training workflow, see [Quick model training](docs/rust_quick_test.md#7-quick-model-training-workflow) and `scripts/run_quick_train_chr21.sh`.
*   Oxford Nanopore (ONT) data with dwelling time feature, see [ONT Dwelling Time Quick Demo](docs/quick_demo/ont_mv_quick_demo.md).
*   Oxford Nanopore (ONT) data, see [ONT Quick Demo](docs/quick_demo/ont_quick_demo.md).
*   PacBio HiFi data, see [PacBio HiFi Quick Demo](docs/quick_demo/pacbio_hifi_quick_demo.md).
*   Illumina NGS data, see [Illumina Quick Demo](docs/quick_demo/illumina_quick_demo.md).

<!-- **Run Clair3 ONT quick demo using pre-built docker image:**

```bash
cd ${HOME}
wget "http://www.bio8.cs.hku.hk/clair3/demo/clair3_ont_quick_demo.sh"
chmod +x clair3_ont_quick_demo.sh
./clair3_ont_quick_demo.sh
```

Check the results using `less ${HOME}/clair3_ont_quickDemo/output/merge_output.vcf.gz` -->

----

## Installation

For step-by-step native and Docker installation, see [Installing Clair3-Rust](docs/rust_installation.md). After installation, use the [Clair3-Rust quick-test guide](docs/rust_quick_test.md) to verify calling, phasing, and fixture tests.

For the Rust implementation history, optimization milestones, rejected experiments, dependency policy, and measured output comparisons, see the [Rust optimization and verification report](docs/rust_optimization.md). The [project prompt history](docs/clair3_rust_prompts.md) records the user requests that guided this branch. The [reference-baseline guide](docs/baselines.md) explains how the parity tests compare the native implementation against the original Clair3 and how those reference outputs are regenerated.

Accuracy was evaluated independently against the GIAB HG002 v5.0q truth set with hap.py: the original implementation and this branch produce **byte-identical** accuracy reports on both native Linux x86_64 and native macOS ARM64 (SNP F1 0.9976 and 0.9975 respectively; INDEL F1 0.9725 in both), while the branch completes the same chr20 workload in 83.37 s against the original's 416.68 s on native Linux x86_64. Models trained by either implementation also agree to within 0.00003 SNP F1 and 0.00014 INDEL F1 on an independent region. See the [accuracy evaluation](docs/accuracy_evaluation.md). For merging upstream `main` into this branch, follow the [upstream synchronisation playbook](docs/upstream_sync.md). Hosted CI for this branch is defined in [.github/workflows/ci.yml](.github/workflows/ci.yml).

The scientific write-up of this work — insights and best practices for maintaining and upgrading popular scientific software, using the Clair3 Rust rewrite as a worked example — is in the [manuscript prepared for *Bioinformatics*](docs/bioinformatics_submission.md).

Clair3 v2.0 uses **PyTorch** as its deep learning framework. For GPU-accelerated calling on Linux and Apple Silicon, please refer to the [GPU quick start guide](docs/gpu_quick_start.md).

> **Important**: CPU and GPU implementations are provided as separate Dockerfiles. Use `Dockerfile.gpu` for NVIDIA CUDA acceleration, or build locally with the `cuda` feature. Apple Silicon uses the `mps` device.

### Option 1. Build an environment with Mamba/Conda

Install Mamba or Conda on your machine from [miniforge](https://github.com/conda-forge/miniforge). We recommend using Mamba because it is much faster than Conda.

Clair3's calling, tensor generation, training, checkpoint conversion, and metrics are implemented in Rust. **Core calling and training do not require Python, PyPy, or TensorFlow.** The native build links LibTorch and HTSlib directly and reads training HDF5 files without h5py. Samtools, bgzip, and tabix are external command-line tools. WhatsHap phasing uses Python 3 and the unmodified upstream `whatshap==2.8` package, installed automatically by `make python_tools` and both Dockerfiles. For this tested version, Clair3 schedules independent phase blocks in parallel using four times the requested worker count when enough logical CPUs are available, prepares BAM alleles natively, selects reads with its own read selector, and decodes alignment spans with four HTSlib threads. The upstream DP solver is not replaced or modified; other WhatsHap versions use the stock phasing path. ONT and HiFi fall back to LongPhase when WhatsHap is unavailable. Illumina phasing uses WhatsHap, or can be disabled with `--no_phasing_for_fa`. The upstream `--gender` and `--par_regions_bed` options are implemented natively; see [the gender option guide](docs/gender_option.md).

**Step 1: Install native build tools**

Install [Rust](https://rustup.rs/) 1.88.0 or newer, CMake 3.26 or newer, a C++20-capable C/C++ compiler, curl, and the bioinformatics tools you intend to use. The Docker build installs CMake 3.31.6.

```bash
rustup toolchain install 1.88.0
rustup default 1.88.0

mamba create -n clair3_v2 \
  -c conda-forge \
  -c bioconda \
  python=3.11 \
  pip \
  samtools \
  longphase \
  zstd \
  xz \
  cmake \
  make \
  clang \
  curl \
  parallel \
  -y
mamba activate clair3_v2
```

Ubuntu 22.04's `samtools` package is version 1.13 and is too old for Clair3. Use the Conda package or build a newer unmodified upstream release, such as samtools 1.24, instead.

On Linux, LibTorch is downloaded automatically by the Rust build when `LIBTORCH` is not set. On macOS, `make` installs the official PyTorch 2.13 wheel with pip and uses the upstream `LIBTORCH_USE_PYTORCH=1` build path. To use an existing LibTorch installation instead, set `LIBTORCH` to its root directory (containing `include` and `lib`), with the complete ATen C++ headers and libraries. If the distribution uses the old C++ ABI, also set `LIBTORCH_CXX11_ABI=0`. Intel Macs need a compatible local installation because official PyTorch 2.13 macOS wheels are ARM64-only.

Building LongPhase from source on macOS requires a compiler with OpenMP support; Apple Clang alone is insufficient. Install an OpenMP-capable GCC toolchain and, if necessary, select it explicitly with `make LONGPHASE_CC=gcc-15 LONGPHASE_CXX=g++-15`. A Conda-provided LongPhase can also be used directly.

**Step 2: Clone and build Clair3**

```bash
cd ${HOME}
git clone --branch clair3-rust --single-branch https://github.com/HKU-BAL/Clair3.git
cd Clair3
export CLAIR3_PATH=$(pwd)

# Install upstream tools, then build the native executable and LongPhase.
make PREFIX=${CONDA_PREFIX}

# Alternatively, use an existing LibTorch installation.
# make PREFIX=${CONDA_PREFIX} LIBTORCH=/path/to/libtorch
```

The executable is installed as `${CONDA_PREFIX}/bin/clair3`; LibTorch libraries are installed under `${CONDA_PREFIX}/lib/clair3`. Gloo is downloaded from the pinned upstream commit during the build, and `torch-sys` comes from crates.io. No third-party source patches or vendored dependency copies are used. Python packages are installed from their official upstream distributions without local modifications.

Legacy TensorFlow checkpoint conversion is included in the default native build; use `clair3 ConvertCheckpoint`. Full-alignment conversion also requires `--add_indel_length` to include the production indel-length model features.

**Step 3: Download pre-trained models (optional)**

Download the official pre-trained PyTorch models into the active Conda environment:

```bash
make models PREFIX="${CONDA_PREFIX}"
```

Individual models can also be downloaded from the [Clair3 model directory](https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/).

**Step 4: Run Clair3**

After completing the installation, you can run Clair3 using:

```bash
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500
${CLAIR3_PATH}/run_clair3.sh \
  --bam_fn=input.bam \
  --ref_fn=ref.fa \
  --threads=${THREADS} \
  --platform="ont" \
  --model_path="${CONDA_PREFIX}/bin/models/${MODEL_NAME}" \
  --output=${OUTPUT_DIR}
```

**Note**: You can also run Clair3 directly using `${CLAIR3_PATH}/run_clair3.py`, or through the legacy `python3 ${CLAIR3_PATH}/run_clair3.py` form. Both delegate to the native implementation; Python is not required when invoking the shell launchers directly.

### Option 2. Docker image

Build the CPU image locally with `docker build -f Dockerfile -t clair3-rust:local .`. The Dockerfile supports Linux x86_64 and ARM64. ARM64 uses the official PyTorch wheel and builds LongPhase from unmodified upstream source; x86_64 uses the prebuilt downloads. Both architectures were validated locally, with x86_64 tested under `linux/amd64` emulation on an ARM64 host. The native WhatsHap selector supports both C++ string ABIs of the official 2.8 core.

> **Note**: This image supports CPU execution. For NVIDIA CUDA, use `Dockerfile.gpu`; for Apple Silicon, use the native installation. See the [GPU quick start guide](docs/gpu_quick_start.md).

Published images on [Docker Hub](https://hub.docker.com/r/hkubal/clair3) are not asserted to contain this branch. The examples below use the locally built `clair3-rust:local` image.

**Caution**: Absolute path is needed for both `INPUT_DIR` and `OUTPUT_DIR`.

```bash
INPUT_DIR="[YOUR_INPUT_FOLDER]"        # e.g. /home/user1/input (absolute path needed)
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"      # e.g. /home/user1/output (absolute path needed)
THREADS="[MAXIMUM_THREADS]"            # e.g. 8
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  clair3-rust:local \
  --bam_fn=${INPUT_DIR}/input.bam \    ## change your bam file name here
  --ref_fn=${INPUT_DIR}/ref.fa \       ## change your reference file name here
  --threads=${THREADS} \               ## maximum threads to be used
  --platform="ont" \                   ## options: {ont,hifi,ilmn}
  --model_path="/opt/models/${MODEL_NAME}" \
  --output=${OUTPUT_DIR}               ## absolute output path prefix
```

**Note**: The Docker entry point supplies the `run` subcommand automatically; pass only the options shown above.

Check [Usage](#Usage) for more options.

### Option 3. Singularity

> **Note**: This published-image Singularity example supports CPU execution and is retained for the upstream distribution; it has not been validated with the `clair3-rust` branch. The validated branch workflow uses the local Docker image from Option 2. For GPU or Apple Silicon acceleration, see the [GPU quick start guide](docs/gpu_quick_start.md).

**Caution**: Absolute path is needed for both `INPUT_DIR` and `OUTPUT_DIR`.

```bash
INPUT_DIR="[YOUR_INPUT_FOLDER]"        # e.g. /home/user1/input (absolute path needed)
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"      # e.g. /home/user1/output (absolute path needed)
THREADS="[MAXIMUM_THREADS]"            # e.g. 8
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

conda config --add channels defaults
conda create -n singularity-env -c conda-forge singularity -y
conda activate singularity-env

# singularity pull docker pre-built image
singularity pull docker://hkubal/clair3:v2.0.0

# run clair3 like this afterward
singularity exec \
  -B ${INPUT_DIR},${OUTPUT_DIR} \
  clair3_v2.0.0.sif \
  /opt/clair3/run_clair3.sh \
  --bam_fn=${INPUT_DIR}/input.bam \    ## change your bam file name here
  --ref_fn=${INPUT_DIR}/ref.fa \       ## change your reference file name here
  --threads=${THREADS} \               ## maximum threads to be used
  --platform="ont" \                   ## options: {ont,hifi,ilmn}
  --model_path="/opt/models/${MODEL_NAME}" \
  --output=${OUTPUT_DIR}               ## absolute output path prefix
```

**Note**: You can also use `/opt/clair3/run_clair3.py` instead of `/opt/clair3/run_clair3.sh` in the Singularity command above.

----

## Usage

### General Usage

**Caution**:  Use `=value` to assign parameter value, e.g. `--bed_fn=fn.bed` instead of `--bed_fn fn.bed`.

```bash
./run_clair3.sh \
  --bam_fn=${BAM} \
  --ref_fn=${REF} \
  --threads=${THREADS} \
  --platform="ont" \               ## options: {ont,hifi,ilmn}
  --model_path=${MODEL_PREFIX} \   ## model path prefix
  --output=${OUTPUT_DIR}           ## output path prefix
  --include_all_ctgs               ## use this for non-human species
## pileup output file: ${OUTPUT_DIR}/pileup.vcf.gz
## full-alignment output file: ${OUTPUT_DIR}/full_alignment.vcf.gz
## Clair3 final output file: ${OUTPUT_DIR}/merge_output.vcf.gz
## If --include_all_ctgs, --ctg_name, --bed_fn are not used, variants in chr{1..22,X,Y} and {1..22,X,Y} are called.
```

**Note**: You can also use `run_clair3.py` instead of `./run_clair3.sh` with the same arguments.

### Options

**Required parameters:**

```bash
  -b, --bam_fn=FILE             BAM file input. The input file must be samtools indexed.
  -f, --ref_fn=FILE             FASTA reference file input. The input file must be samtools indexed.
  -m, --model_path=STR          The folder path containing a Clair3 model (requiring pileup.pt and full_alignment.pt model files).
  -t, --threads=INT             Requested worker threads for parallel calling and phasing, default: 1.
  -p, --platform=STR            Select the sequencing platform of the input. Possible options: {ont,hifi,ilmn}.
  -o, --output=PATH             VCF/GVCF output directory.
```

**Other parameters:**

 **Caution**:  Use `=value` for optional parameters, e.g., `--bed_fn=fn.bed` instead of `--bed_fn fn.bed`

```bash
      --bed_fn=FILE             Call variants only in the provided bed regions.
      --vcf_fn=FILE             Candidate sites VCF file input, variants will only be called at the sites in the VCF file if provided.
      --ctg_name=STR            The name of the sequence to be processed.
      --sample_name=STR         Define the sample name to be shown in the VCF file.
      --qual=FLOAT              If set, variants with >$qual will be marked PASS, or LowQual otherwise. Default: 2.0.
      --samtools=STR            Path of samtools, samtools >= 1.15.1 is required.
      --whatshap=STR            Optional path of whatshap >= 1.7; ONT and HiFi fall back to LongPhase if unavailable.
      --longphase=STR           Path of longphase, used for phasing when WhatsHap is unavailable.
      --python=STR              Legacy compatibility option; no Python runtime is required.
      --pypy=STR                Legacy compatibility option; no PyPy runtime is required.
      --parallel=STR            Legacy compatibility option; parallel execution is native.
      --chunk_size=INT          The size of each chunk for parallel processing, default: 5000000.
      --pileup_only             Use the pileup model only when calling, default: disable.
      --print_ref_calls         Show reference calls (0/0) in VCF file, default: disable.
      --include_all_ctgs        Call variants on all contigs, otherwise call in chr{1..22,X,Y} and {1..22,X,Y}, default: disable.
      --gvcf                    Enable GVCF output, default: disable.
      --use_whatshap_for_intermediate_phasing
                                           Phase high-quality heterozygous variants using whatshap for full-alignment model calling, default: enable.
      --use_longphase_for_intermediate_phasing
                                           Phase high-quality heterozygous variants using longphase for full-alignment model calling, default: disable.
      --use_whatshap_for_final_output_phasing
                                           Phase the output variants using whatshap, default: disable.
      --use_longphase_for_final_output_phasing
                                           Phase the output variants using longphase, default: disable.
      --use_whatshap_for_final_output_haplotagging
                                           Haplotag input BAM using output phased variants using whatshap, default: disable.
      --enable_phasing          It means `--use_whatshap_for_final_output_phasing`. The option is retained for backward compatibility.
      --longphase_for_phasing   It means `--use_longphase_for_intermediate_phasing`. The option is retained for backward compatibility.
      --disable_c_impl          Legacy compatibility flag; the native Rust implementation is always used.
      --remove_intermediate_dir Remove intermediate directory, including intermediate phased BAM, pileup and full-alignment results. default: disable.
      --snp_min_af=FLOAT        Minimum SNP AF required for a candidate variant. Lowering the value might increase a bit of sensitivity in trade of speed and accuracy, default: ont:0.08,hifi:0.08,ilmn:0.08.
      --indel_min_af=FLOAT      Minimum Indel AF required for a candidate variant. Lowering the value might increase a bit of sensitivity in trade of speed and accuracy, default: ont:0.15,hifi:0.08,ilmn:0.08.
      --var_pct_full=FLOAT      EXPERIMENTAL: Specify an expected percentage of low quality 0/1 and 1/1 variants called in the pileup mode for full-alignment mode calling, default: 0.7 for ont, 0.3 for hifi and ilmn.
      --ref_pct_full=FLOAT      EXPERIMENTAL: Specify an expected percentage of low quality 0/0 variants called in the pileup mode for full-alignment mode calling, default: 0.3 for ilmn and hifi, 0.1 for ont.
      --var_pct_phasing=FLOAT   EXPERIMENTAL: Specify an expected percentage of high quality 0/1 variants used in WhatsHap phasing, default: 0.8 for ont guppy5 and 0.7 for other platforms.
      --pileup_model_prefix=STR EXPERIMENTAL: Model prefix in pileup calling, default: pileup.
      --fa_model_prefix=STR     EXPERIMENTAL: Model prefix in full-alignment calling, default: full_alignment.
      --min_mq=INT              EXPERIMENTAL: If set, reads with mapping quality with <$min_mq are filtered, default: 5.
      --min_bq=INT              EXPERIMENTAL: Accepted for native C compatibility; nonzero values do not filter bases in the original native C path or this rewrite. The legacy non-CFFI path instead filters them through samtools.
      --min_coverage=INT        EXPERIMENTAL: Minimum coverage required to call a variant, default: 2.
      --min_contig_size=INT     EXPERIMENTAL: If set, contigs with contig size<$min_contig_size are filtered, default: 0.
      --fast_mode               EXPERIMENTAL: Skip variant candidates with AF <= 0.15, default: disable.
      --haploid_precise         EXPERIMENTAL: Enable haploid calling mode. Only 1/1 is considered as a variant, default: disable.
      --haploid_sensitive       EXPERIMENTAL: Enable haploid calling mode. 0/1 and 1/1 are considered as a variant, default: disable.
      --gender=STR              Sample gender for sex-chromosome-aware calling. Possible options: {unknown,male,female}, default: unknown.
      --par_regions_bed=FILE    Pseudo-autosomal region BED file for male calling, local path only. See docs/gender_option.md.
      --no_phasing_for_fa       EXPERIMENTAL: Call variants without whatshap phasing in full alignment calling, default: disable.
      --call_snp_only           EXPERIMENTAL: Call candidates pass SNP minimum AF only, ignore Indel candidates, default: disable.
      --enable_long_indel       EXPERIMENTAL: Call long Indel variants(>50 bp), default: disable.
      --keep_iupac_bases        EXPERIMENTAL: Keep IUPAC reference and alternate bases, default: convert all IUPAC bases to N.
      --base_err=FLOAT          EXPERIMENTAL: Estimated base error rate when enabling gvcf option, default: 0.001.
      --gq_bin_size=INT         EXPERIMENTAL: Default gq bin size for merge non-variant block when enabling gvcf option, default: 5.
      --enable_variant_calling_at_sequence_head_and_tail
                                EXPERIMENTAL: Enable variant calling the candidates that are at the head or tail of a sequence, or have no coverage at one or more positions in the flanking 16bp. Enable for amplicon sequencing data. Default: disable.
      --output_all_contigs_in_gvcf_header
                                EXPERIMENTAL: Enable output all contigs in gvcf header. Default: disable.
      --enable_dwell_time       Enable signal-aware variant calling using nanopore dwell time (requires ONT BAM with mv tags from Dorado). Default: disable.
      --use_gpu                 Enable GPU-accelerated variant calling. Default: disable.
      --device=STR              Select the GPU device, e.g. 'cuda:0' or 'mps'. Default: cuda:0 when --use_gpu is enabled.
```

#### Call variants in a chromosome

```bash
CONTIGS_LIST="[YOUR_CONTIGS_LIST]"     # e.g "chr21" or "chr21,chr22"
INPUT_DIR="[YOUR_INPUT_FOLDER]"        # e.g. /home/user1/input  (absolute path needed)
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"      # e.g. /home/user1/output (absolute path needed)
THREADS="[MAXIMUM_THREADS]"            # e.g. 8
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  clair3-rust:local \
  --bam_fn=${INPUT_DIR}/input.bam \    ## change your bam file name here
  --ref_fn=${INPUT_DIR}/ref.fa \       ## change your reference file name here
  --threads=${THREADS} \               ## maximum threads to be used
  --platform="ont" \                   ## options: {ont,hifi,ilmn}
  --model_path="/opt/models/${MODEL_NAME}" \
  --output=${OUTPUT_DIR} \             ## absolute output path prefix
  --ctg_name=${CONTIGS_LIST}
```

#### Call variants at known variant sites

```bash
KNOWN_VARIANTS_VCF="[YOUR_VCF_PATH]"   # e.g. /home/user1/known_variants.vcf.gz (absolute path needed)
INPUT_DIR="[YOUR_INPUT_FOLDER]"        # e.g. /home/user1/input (absolute path needed)
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"      # e.g. /home/user1/output (absolute path needed)
THREADS="[MAXIMUM_THREADS]"            # e.g. 8
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  clair3-rust:local \
  --bam_fn=${INPUT_DIR}/input.bam \    ## change your bam file name here
  --ref_fn=${INPUT_DIR}/ref.fa \       ## change your reference file name here
  --threads=${THREADS} \               ## maximum threads to be used
  --platform="ont" \                   ## options: {ont,hifi,ilmn}
  --model_path="/opt/models/${MODEL_NAME}" \
  --output=${OUTPUT_DIR} \             ## absolute output path prefix
  --vcf_fn=${KNOWN_VARIANTS_VCF}
```

#### Call variants at specific sites or bed regions

We highly recommended using BED file to define the regions of interest like:

```shell
# define 0-based "ctg start end" if at specific sites
CONTIGS="[YOUR_CONTIGS_NAME]"          # e.g. chr22
START_POS="[YOUR_START_POS]"           # e.g. 0
END_POS="[YOUR_END_POS]"               # e.g 10000
echo -e "${CONTIGS}\t${START_POS}\t${END_POS}" > /home/user1/tmp.bed ## change directory accordingly
```

Then run Clair3 like this:

```bash
BED_FILE_PATH="[YOUR_BED_FILE]"        # e.g. /home/user1/tmp.bed (absolute path needed)
INPUT_DIR="[YOUR_INPUT_FOLDER]"        # e.g. /home/user1/input (absolute path needed)
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"      # e.g. /home/user1/output (absolute path needed)
THREADS="[MAXIMUM_THREADS]"            # e.g. 8
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  clair3-rust:local \
  --bam_fn=${INPUT_DIR}/input.bam \    ## change your bam file name here
  --ref_fn=${INPUT_DIR}/ref.fa \       ## change your reference file name here
  --threads=${THREADS} \               ## maximum threads to be used
  --platform="ont" \                   ## options: {ont,hifi,ilmn}
  --model_path="/opt/models/${MODEL_NAME}" \
  --output=${OUTPUT_DIR} \             ## absolute output path prefix
  --bed_fn=${BED_FILE_PATH}
```

#### Call variants in non-diploid organisms (Haploid calling)

```bash
INPUT_DIR="[YOUR_INPUT_FOLDER]"        # e.g. /home/user1/input (absolute path needed)
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"      # e.g. /home/user1/output (absolute path needed)
THREADS="[MAXIMUM_THREADS]"            # e.g. 8
MODEL_NAME="[YOUR_MODEL_NAME]"         # e.g. r1041_e82_400bps_sup_v500

docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  clair3-rust:local \
  --bam_fn=${INPUT_DIR}/input.bam \    ## change your bam file name here
  --ref_fn=${INPUT_DIR}/ref.fa \       ## change your reference file name here
  --threads=${THREADS} \               ## maximum threads to be used
  --platform="ont" \                   ## options: {ont,hifi,ilmn}
  --model_path="/opt/models/${MODEL_NAME}" \
  --output=${OUTPUT_DIR} \
  --no_phasing_for_fa \                ## disable phasing for full-alignment
  --include_all_ctgs \                 ## call variants on all contigs in the reference fasta
  --haploid_precise \                  ## optional(enable --haploid_precise or --haploid_sensitive) for haploid calling
  --enable_variant_calling_at_sequence_head_and_tail ##optional (Enable variant calling in sequence head and tail start or end regions)
```
----

## Dwelling Time Feature

Clair3 v2.0 introduces signal-aware variant calling for Oxford Nanopore data. When enabled, the dwell time (signal duration per base) extracted from BAM `mv` tags is used as an additional input channel to the full-alignment model, improving variant calling accuracy.

**Quick usage:**

```bash
./run_clair3.sh \
  --bam_fn=input.bam \
  --ref_fn=ref.fa \
  --threads=8 \
  --platform="ont" \
  --model_path="${MODEL_PATH}" \
  --output=${OUTPUT_DIR} \
  --enable_dwell_time
```

**Requirements:**
- BAM file must contain `mv` (move table) tags produced by Dorado with `--emit-moves`
- Platform must be `ont`
- ONT full-alignment tensor generation with dwell time enabled (implemented natively in Rust)

For a complete guide including training with dwell time, see [Dwelling Time Feature Documentation](docs/dwelling_time.md). For a quick demo, see [ONT Dwelling Time Quick Demo](docs/quick_demo/ont_mv_quick_demo.md).

----

## Tips

### Dealing with amplicon data
* Use the `--enable_variant_calling_at_sequence_head_and_tail` option.
* If you are dealing with amplicon data with excessively high depth coverage, please try setting `--var_pct_full`, and `--ref_pct_full` to `1`. If you are dealing with human data, set `--var_pct_phasing` to `1`. If you are dealing with non-human data, enable the `--no_phasing_for_fa` option. Please refer to discussion [#160](https://github.com/HKU-BAL/Clair3/issues/160#issuecomment-1396743261), and [#240](https://github.com/HKU-BAL/Clair3/issues/240) for more details.


----

## Postprocessing scripts

### `SwitchZygosityBasedOnSVCalls` module
The module takes a Clair3 VCF and a Sniffle2 VCF as inputs. It switches the zygosity from homozygous to heterozygous of a Clair3 called SNP that matches the following two criteria: 1) AF<=0.7, and 2) the flanking 16bp of the SNP is inside one or more SV deletions given in the Sniffle2 VCF. The usage is as follows.

```shell
${CLAIR3_PATH}/clair3.py SwitchZygosityBasedOnSVCalls
      --bam_fn input.bam
      --clair3_vcf_input clair3_input.vcf.gz
      --sv_vcf_input sniffle2.vcf.gz
      --vcf_output output.vcf
      --threads 8
```

This postprocessing script was inspired by Philipp Rescheneder from ONT. There are heterozygous SNPs that overlap large deletion, and some of these SNPs are clinically significant. Clair3 doesn't call structural variants and might incorrectly output these SNPs as homozygous SNP but with relatively low AF and QUAL. Given a Sniffle2 SV VCF, the script relabels these SNPs as heterozygous, and adds two INFO tags: 1) SVBASEDHET flag, and 2) ORG_CLAIR3_SCORE that shows the original Clair3 QUAL score. The new QUAL of an SNP that switched zygosity will be the top QUAL of the deletions that overlapped the SNP. 

----

## Folder Structure and Submodule Descriptions

The implementation is organized as native Rust modules under `src/`:

Path | Purpose
---: | ---
`src/call/` | Model inference and VCF decoding.
`src/tensor/` | Pileup, full-alignment, dwell-time, and label generation.
`src/realign/` | Illumina local realignment, scalar alignment, and de Bruijn consensus.
`src/pipeline/` | Calling orchestration, phasing, GVCF, post-processing, and training helpers.
`src/model/` | Native pileup, full-alignment, and Bloom model architectures.
`src/train/` | Training, HDF5 archives, TensorFlow checkpoint conversion, and distributed execution.
`csrc/` | Small C++ bridge for LibTorch and C10d, plus the first-party phasing read selector.
`build.rs` | Download pristine Gloo and checksum-verified WhatsHap headers; build native helpers without changing the WhatsHap DP solver.
`Cargo.toml`, `Cargo.lock` | Native dependencies resolved from crates.io without source patches.
`tests/` | Unit, integration, and differential parity tests.

Run `clair3 --help` or `clair3 <command> --help` for command options. `run_clair3.sh` and `run_clair3.py` are shell launchers for the standard workflow; `clair3.py` is a shell launcher for individual commands. Python and PyPy are not required to execute these launchers; Python 3 is required only when using WhatsHap or the macOS PyTorch-wheel build path.

----

## Training Data

Clair3 trained both its pileup and full-alignment models using four GIAB samples (HG001, HG002, HG004 and HG005), excluded HG003. On ONT, we also trained a model using HG001, 2, 3, and 5, excluded HG004. All models were trained with chr20 excluded (including only chr1-19, 21, 22). 

|  Platform   |   Reference   |      Aligner      | Training samples |
| :---------: | :-----------: | :---------------: | :--------------: |
|     ONT     | GRCh38_no_alt |     minimap2      | HG001,2,(3\|4),5 |
| PacBio HiFi Sequel II | GRCh38_no_alt |       pbmm2       |   HG001,2,4,5    |
| PacBio HiFi Revio | GRCh38_no_alt |       pbmm2       |   HG002,4   |
|  Illumina   |    GRCh38     | BWA-MEM/NovoAlign |   HG001,2,4,5    |

Please find more details about the training data and links at [Training Data](docs/training_data.md).

----

## VCF/GVCF Output Formats

Clair3 supports both VCF and GVCF output formats. Clair3 uses VCF version 4.2 specifications. Specifically, Clair3 adds a `P` INFO tag to the results called using a pileup model, and a `F` INFO tag to the results called using a full-alignment model.

Clair3 outputs a GATK-compatible GVCF format that passes GATK's `ValidateVariants` module. Different from DeepVariant that uses `<*>` to represent any possible alternative allele, Clair3 uses `<NON_REF>`, the same as GATK.

Clair3 GVCF files can be merged with GLNexus. A GLNexus caller based configuration file is available [Download](http://www.bio8.cs.hku.hk/clair3_trio/config/clair3.yml).
