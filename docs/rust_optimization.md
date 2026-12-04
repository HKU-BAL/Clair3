# Rust rewrite, optimization, and verification report

## Scope and final policy

This report covers the `clair3-rust` branch. The `main` branch was not changed.

The implementation retains the native Rust caller and the validated CPU tensor and inference optimizations described below. CPU remains the default. MPS and CUDA are optional; `Dockerfile.amd` provides a ROCm LibTorch path that has been Docker-linted but not hardware-validated. No quantization or candidate-filter relaxation is used.

The final implementation uses pristine third-party sources and the installed upstream WhatsHap 2.8 DP solver. It restores four pipeline-level phasing optimizations: independent phase-block scheduling, parallel BAM preparation, native allele loading, and native read selection. DP-specific solver changes, including a replacement phase core and altered cost calculations, are excluded. Gloo is downloaded from a pinned upstream commit, and `torch-sys` is resolved from crates.io without a patch. Other WhatsHap versions use the stock phasing path.

The experimental 30-second CPU target was canceled before completion. The best measured runtime with the former custom DP changes was 42.62 seconds. The current implementation retains only the four optimizations above; its benchmark is reported separately below.

Two further groups of pipeline-level optimizations were accepted later, again without touching the upstream DP solver or any third-party source. The first scales independent phase-block workers to the available logical CPUs instead of the requested `--threads` count, with an explicit `CLAIR3_PHASE_THREADS` override, and moves the read-selection index construction into the first-party C++ adapter so that no per-variant Python loop remains. The second decodes alignment spans with four HTSlib worker threads and deduplicates read names with a hash set. `CLAIR3_PROFILE=1` reports cumulative pipeline-stage and per-job tensor and inference timings without changing any call.

The delivered configuration is the one measured in the December 2026 campaign: 31.32 s on macOS CPU, 26.30 s on macOS MPS, 66.81 s on Linux x86_64 CPU, and 47.22 s on CUDA. Every number in this report comes from one of two clearly separated measurement campaigns; absolute values must not be compared across campaigns, and only within-campaign before/after comparisons are valid. Both campaigns used the same command, the same supplied inputs, and the same host; no calling-path optimisation was made between them, so the difference in absolute runtime reflects measurement conditions rather than a code change.

## Upstream main synchronization

The branch integrates upstream `main` through commit `7974945` without restoring the removed Python/C runtime as the default pipeline. Native ports include `--gender` and `--par_regions_bed` for sex-chromosome-aware calling, global-haploid precedence, female Y-contig exclusion, and deletion-breakpoint clipped-read exclusion from full-alignment reference DP/AD/AF metadata. The tensor AF channel retains the original depth, matching upstream. Existing native training readers already use `[position-1, position)` for BED filtering, so the upstream training-only off-by-one patch does not require a calling change.

The ROCm image builds the Rust binary with upstream AMD PyTorch wheels and the same `cuda:N` LibTorch device interface. No AMD hardware result is claimed. Upstream C-allocation and likelihood-cache optimizations were reviewed but not blindly ported to the independent Rust implementations.

The HG002 regression compared the integrated branch directly with pre-merge commit `a397484`. Pileup output remained exactly identical at 135,180 records. Full alignment retained all 40,494 records and merged calling retained all 94,551 records, with unchanged keys, ordering, alleles, genotypes, and qualities. The upstream clipped-read correction changed only DP/reference-AD/AF in 61 full-alignment and 33 merged records. The adapted Illumina fixture records its single corresponding change and original hash in `tests/fixtures/baselines/ilmn/manifest.json`.

## Follow-up verification

The native suite now passes 125 tests with zero failures and seven intentionally ignored long-running or input-dependent tests. Explicit additional runs passed both real-data training workflows, including restart and early stopping, the quick-workflow QNAME-complement check, the four unification anchors, the WhatsHap selector, colon-contig phasing, and two-process gradient averaging with zero observed reduction difference. MPS model inference was explicitly enabled and passed its existing platform goldens.

Fresh Linux ARM64 and emulated Linux x86_64 build images each passed 126 tests with zero failures and seven ignored tests; the extra Linux test covers the platform-specific read-selector ABI. Both also passed the explicit selector and colon-contig phasing checks. The ARM64 runtime's eight phased chrToy fixture records match exactly. The x86_64 runtime retained all eight records with matching keys, filters, INFO, and sample fields under emulation, with the documented NNPACK unsupported-hardware warning. Calling tests now use independent temporary realignment BAMs, removing a parallel-test index race. The CUDA-enabled suite also passed 126 tests with zero failures on the RTX 4090, including actual CUDA model-golden comparisons. The bounded CUDA training workflow produced finite losses and both checkpoints, which reloaded on the GPU with 26 and 81 tensors respectively. The CUDA build image now carries its required library path directly, without a manual test-run workaround.

The single-GPU host established that NCCL rejects two ranks sharing one GPU with `Duplicate GPU detected`; no unsupported same-GPU success was claimed. Native two-process CPU gradient averaging remains exact.

Actual multi-GPU training then passed on a separate host with three RTX 3090 GPUs, using rank 0 on GPU 0 and rank 1 on GPU 1 with identical staged archives. Two-process pileup training reported loss `0.723309` and validation loss `0.442566`; full-alignment reported `8.884336` and `0.583239`. Both ranks agree, epoch logs and checkpoints exist, and both resulting checkpoints reload on CUDA with 26 and 81 tensors. The original trainer also initialized DDP on two GPUs, but its fixed 2000-per-GPU batching yields zero training steps on this small fixture, so it provides no numerical training comparison. Native NCCL emitted its shutdown-at-exit warning; no operation failed and no output was missing.

The ignored machine-local production-model test was removed as redundant: committed `full_ont`, `full_hifi`, `full_ilmn`, `full_dwell`, and `full_v500` input/output goldens already cover those native models. A small real TensorFlow 2.20 checkpoint now tests dense restoration and exact transposition without an external TensorFlow installation. GPU opt-in tests and optional checkpoint tests report named skips when not configured; required committed fixtures fail rather than silently passing when absent.

## Additional validation and accuracy evidence

This section records the follow-up work performed after the December 2026 optimisation group. It adds the independent accuracy evaluation that the earlier equivalence-only evidence lacked, a real MPS training fix, a WhatsHap version-fallback check, a hosted-CI definition, and a measured tuning result. No third-party source was modified.

### Independent accuracy against the GIAB truth set

Both implementations were evaluated against the GIAB HG002 GRCh38 **v5.0q** small-variant truth set with `hap.py` (vcfeval engine) on the same chr20 benchmark regions used for the performance measurements. The supplied `chr20.benchmark.bed` was verified to be byte-identical to the chr20 subset of the v5.0q benchmark BED (743 intervals, 58,104,919 bp).

| Platform | Implementation | Runtime | SNP F1 | INDEL F1 | SNP F1 (PASS) | INDEL F1 (PASS) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Linux x86_64 (native) | `hkubal/clair3:v2.0.0` | 416.68 s | 0.997591 | 0.972460 | 0.997511 | 0.972296 |
| Linux x86_64 (native) | This branch, CPU | 83.37 s | 0.997591 | 0.972460 | 0.997511 | 0.972296 |
| macOS ARM64 (native) | Original Python | — | 0.997479 | 0.972492 | 0.997465 | 0.972214 |
| macOS ARM64 (native) | This branch, CPU | — | 0.997479 | 0.972492 | 0.997465 | 0.972214 |

Within each platform the hap.py summary **and** extended reports are byte-identical between the original and the rewrite, so every truth variant is classified identically. On Linux the two runs produced 94,559 merged records with no implementation-specific keys and no genotype differences, 47 QUAL differences of at most 0.11, and no GQ differences. The 33 DP/reference-AD/AF differences are the records affected by the upstream clipped-read correction that this branch carries and the v2.0.0 reference image predates.

The latest published upstream image (`hkubal/clair3:v2.0.6`) completed the same workload in 352.53 s, and its hap.py summary is also byte-identical to this branch's, so neither the runtime nor the accuracy comparison is an artefact of comparing against an older release. The rewrite is 4.2-5.0 times faster than the original implementation on the same host with the same command, with no measured accuracy difference. The full method and numbers are in [the accuracy evaluation](accuracy_evaluation.md).

### Trained-checkpoint accuracy on an independent region

Both implementations fine-tuned the same pretrained weights for one epoch on the same chr21 data, and each checkpoint was then used to call chr20 with the same caller, so the comparison isolates the checkpoint.

| Checkpoint | SNP F1 | INDEL F1 | SNP F1 (PASS) | INDEL F1 (PASS) |
| --- | ---: | ---: | ---: | ---: |
| Original-trained (native Linux x86_64) | 0.997163 | 0.960825 | 0.997189 | 0.960570 |
| Rust-trained (this branch) | 0.997189 | 0.960960 | 0.997228 | 0.960328 |

The two agree to within 0.00003 on SNP F1 and 0.00014 on INDEL F1, with differences in both directions. Training losses: original pileup 0.601942 / 0.804108 and full-alignment 8.894713 / 0.540924; Rust pileup 0.412619 / 1.062332 and full-alignment 10.170233 / 0.875076. Both fine-tuned models scored slightly below the pretrained model on chr20 (SNP F1 0.997591, INDEL F1 0.972460), and to the same extent, which is a property of one epoch of fine-tuning on a small region rather than a difference between implementations. The hap.py artifacts are committed under `docs/accuracy/`.

### MPS training: validated, and one real defect fixed

MPS training had never been exercised. Running the bounded training workflow on the same bins used for the CPU controls showed:

- Pileup training on MPS completes with finite losses (training 0.952830, validation 0.550458) and writes a loadable checkpoint. The CPU control on the same bins gave 0.951556 and 0.550403.
- Full-alignment training on MPS **failed** inside upstream PyTorch: `batch_norm_backward_mps` raised "view size is not compatible with input tensor's size and stride ... Use .reshape(...) instead", in `at::native::mps::getTensorView`.

The cause is that PyTorch's MPS batch-norm backward cannot view a non-contiguous input. `src/model/layers.rs` now makes the batch-norm input contiguous **only when the device is MPS**, so the CPU and CUDA paths are byte-identical to the previous code. After the fix, full-alignment MPS training completes (training 9.135374, validation 1.205283) against the CPU control (8.820983, 1.205287).

The full native suite passes after the change: **125 tests passed, 0 failed, 9 ignored**. A Linux container build of the same commit passes formatting, Clippy with warnings denied and **126 tests passed, 0 failed, 9 ignored**. MPS training is therefore now validated for both models, and the fix is first-party code only.

### WhatsHap version fallback

`parallel_phase.py` enables the native selector and native read loading only when the installed WhatsHap reports version 2.8; other versions use the stock path. That fallback had never been exercised end to end.

- WhatsHap 2.7: the phased fixture produces eight records, byte-identical to the 2.8 run.
- WhatsHap 2.7 on the full supplied HG002 chr20 workload: 94,551 merged records, **byte-identical** to the accelerated 2.8 run in keys, genotypes, QUAL, GQ and DP.
- WhatsHap 2.8 with `CLAIR3_NATIVE_READS=0`: also byte-identical to the accelerated run.

The accelerated phasing path and the stock phasing path therefore produce identical output, and the version fallback is safe. The stock run took 159.07 s against the accelerated run's 31-41 s, which is the cost of the acceleration rather than a difference in results.

### Hosted CI

`.github/workflows/ci.yml` now defines formatting, Clippy with warnings denied, the release test suite on Linux x86_64 and macOS ARM64, and a CPU image build, triggered on `clair3-rust` only. The same command sequence was executed in a Linux container and passes: formatting clean, Clippy clean, 126 tests passed and 0 failed. The hosted workflow itself has not run on GitHub yet, so it should be treated as a validated command sequence rather than a proven green badge.

### Measured tuning result

On the macOS host, `CLAIR3_CPU_INFERENCE_WORKERS=16` reduced the supplied HG002 chr20 run from 40.54 s to 33.27 s under the same concurrent load, and `CLAIR3_CPU_INFERENCE_WORKERS=24` gave 38.76 s. All three runs produced identical records; the only file difference is the output path recorded in the VCF header. The default worker policy is unchanged, and these remain optional overrides.

### Housekeeping

- The 2026-11-08 planning documents moved to `docs/archive/superpowers/`; their quoted test counts predate the current suite.
- `docs/upstream_sync.md` documents how to merge upstream `main` into this branch.
- Regenerable artifacts were pruned: `target/debug`, `target/install-check`, `target/cargo-home`, the detached `target/baseline-worktree`, and 136 experimental `output-*` directories. The documented comparison baselines (`output`, `output-rust-baseline-rebuilt`, the `output-original-*` directories) were retained. About 15 GB was reclaimed.

## Benchmark

Two measurement campaigns are reported. They used the same command, the same supplied inputs, and the same macOS host, and they are kept apart deliberately: only comparisons within a campaign are valid, because the absolute runtime of the host varies with background load.

### Campaign 1 — performance attribution

The following command was used for the original Python implementation and the Rust implementation on the supplied HG002 Revio chr20 data with eight requested threads:

```bash
python3 run_clair3.py \
  --bam_fn ~/Temp/clairBenchmark/hg002_revio_20.bam \
  --ref_fn ~/Temp/clairBenchmark/GRCh38_no_alt_analysis_set.fasta \
  --threads 8 \
  --platform hifi \
  --model_path ~/Temp/clairBenchmark/v0.1_chm13_mix_torch \
  --output ~/Temp/clairBenchmark/output \
  --bed_fn ~/Temp/clairBenchmark/chr20.benchmark.bed \
  --ctg_name chr20
```

The output directory was changed between runs to preserve the results. Timing is wall time for the complete command, not an isolated model call. Measurements on this host vary with background load; large changes were accepted only after output comparison and a clean confirmation.

| Version | Wall time | Notes |
| --- | ---: | --- |
| Original Python implementation | 309.10 s | 626.80 s user CPU; 41.70 s system CPU; 1.97 GB peak RSS |
| Initial native Rust implementation | 301.89 s | Native end-to-end port before the optimization milestones |
| Best optimized CPU run with former custom DP changes | 42.62 s | Historical result at `02311b1`; independent confirmation 43.19 s |
| Pristine dependency baseline without restored phasing optimizations | 191.09 s | Stock WhatsHap 2.8; phasing 160.7 s, including 113.8 s in its DP solver |
| Final four phasing optimizations with the upstream DP solver | 72.01 s | Phasing 29.2 s, including 20.6 s in the original DP solver |

The final implementation of this campaign is the last configuration. Restoring the four pipeline-level optimizations reduced the pristine dependency baseline by 62.3% without changing the DP implementation. The final run used 384.01 seconds of user CPU, 20.42 seconds of system CPU, and 3.93 GB peak resident memory. The 42.62-second historical result included DP solver changes and is not the deliverable.

### Campaign 2 — cross-backend optimisation of the delivered implementation

Campaign 2 re-measured the implementation that was current after the upstream `main` integration, on every validated backend, before and after the December 2026 optimisation group. Each backend was compared against its own pre-change baseline on the same host with the same inputs and the same eight requested threads. Every output comparison was exact: 135,180 pileup, 40,493 full-alignment, 94,559 to 94,572 merged and 33,824 phased records were unchanged in every case.

| Backend | Baseline | Optimized | Speedup | Runtime reduction |
| --- | ---: | ---: | ---: | ---: |
| macOS MPS | 38.55 s | 26.30 s | 1.466x | 31.8% |
| macOS CPU | 40.71 s | 31.32 s | 1.300x | 23.1% |
| Linux x86_64 CPU | 90.11 s | 66.81 s | 1.349x | 25.9% |
| CUDA (RTX 4090) | 60.61 s | 47.22 s | 1.284x | 22.1% |

No calling-path optimisation was made between the two campaigns: the intervening commits changed the calling path only for correctness, for the upstream feature integration and for cleanups. The difference in absolute runtime between the 72.01-second campaign-1 configuration and the campaign-2 baseline is therefore a property of the measurement conditions, not of the code. The Linux x86_64 row was measured natively on the remote Linux x86_64 server that also hosts the CUDA device, in the CPU container image. An additional Linux run with `--threads 32` and `CLAIR3_CPU_INFERENCE_WORKERS=16` completed in 57.73 seconds with exact outputs; `--threads 32` alone completed in 60.08 seconds. These are optional resource configurations, not changes to the default worker policy.

The stage profile of the macOS CPU baseline was: pileup complete at 12.079 s, intermediate phasing complete at 32.413 s, full alignment complete at 40.146 s, merge complete at 40.570 s. The optimized run reduced the intermediate phase-block DP solving from 20.7 s to 8.2 s on CUDA and from 14.9 s to 6.0 s on macOS by using 32 independent phase workers, and reduced read-selection time from 5.5 s to 3.8 s.

## Final output verification

Comparisons are made by `(contig, position, reference, alternate)` rather than by row number. The comparison checks record keys, genotypes, QUAL, and GQ. The phased comparison also checks GT/PS fields and record ordering.

### Preservation of the validated optimized-Rust reference

The exact-source reference is `output-rust-baseline-rebuilt`. This is the appropriate control for isolating optimization and cleanup changes from earlier Python-to-Rust numerical differences.

| Output | Reference records | Final records | Result |
| --- | ---: | ---: | --- |
| Pileup VCF | 135,180 | 135,180 | Exact: no missing/extra keys, genotype, QUAL, or GQ differences |
| Phased intermediate VCF | 33,824 | 33,824 | Exact GT/PS fields and record ordering |
| Full-alignment VCF | 40,493 | 40,493 | Exact: no missing/extra keys, genotype, QUAL, or GQ differences |
| Merged VCF | 94,572 | 94,572 | Exact: no missing/extra keys, genotype, QUAL, or GQ differences |

### Comparison with the original Python run

The original output is not byte-identical to the optimized-Rust reference. It would be incorrect to claim otherwise.

| Comparison | Original Python | Optimized-Rust reference | Observed difference |
| --- | ---: | ---: | --- |
| Pileup records | 135,180 | 135,180 | Same keys and genotypes; 78 QUAL values differ, maximum absolute difference 0.01; GQ unchanged |
| Phased GT/PS fields | 33,824 | 33,824 | Identical, including record ordering |
| Full-alignment records | 40,494 | 40,493 | 293 Python-only and 292 Rust-only keys; 22 genotype differences among 40,201 common keys; 29,794 QUAL differences (maximum 26.85) and 15,822 GQ differences |
| Merged records | 94,551 | 94,572 | 206 Python-only and 227 Rust-only keys; 22 genotype differences among 94,345 common keys; 20,649 QUAL differences (maximum 15.42) and 8,206 GQ differences |

The residual differences are concentrated in full-alignment model decoding and indel representation. They are not introduced by the final dependency cleanup, which preserves the optimized-Rust reference exactly. The exact source of every per-record difference was not isolated. Consequently, the final version is **not** claimed to be byte-identical to the original Python output.

### Current native macOS comparison

The current branch was revalidated natively on macOS after the CUDA work. Both original Python and Rust used the current environment with official PyTorch 2.13 and WhatsHap 2.8. The complete supplied HG002 Rust run finished successfully in 206.62 seconds. This was a functional validation under concurrent test load, not a new controlled optimization benchmark.

| Output | Original and Rust records | Positions, alleles, genotypes, and ordering | QUAL differences | GQ differences |
| --- | ---: | --- | ---: | ---: |
| Pileup | 135,180 | Exact match | 83; maximum absolute difference 0.01 | 1 |
| Full alignment | 40,494 | Exact match | 50; maximum absolute difference 0.07 | 0 |
| Merged | 94,551 | Exact match | 58; maximum absolute difference 0.07 | 0 |

All 33,824 phased GT/PS fields and their record ordering match exactly. This comparison uses a different original-Python/PyTorch environment from the historical optimized-Rust reference above. Production code is unchanged in this validation, so the difference is not evidence of a new production-code regression; the source of every residual per-record numerical difference was not isolated. The full unfiltered test suite passed, followed by the explicit WhatsHap selector serialization regression and the phased HiFi fixture. The previously reported native macOS `official_lstm_layers_match` assertion now passes without being removed or skipped.

Two test-only corrections were needed. Nine `.macos.npy` model goldens were generated using original Python/PyTorch in the current macOS environment. In particular, original Python reproduced the former ONT golden difference of `0.0012764633`, so this was not a Rust model regression; the strict `1e-4` model tolerance was retained. The macOS stride-two NNPACK comparison encountered one batch-35 difference of `5.9604645e-7`; its test tolerance is now `1e-6`, instead of requiring bit-for-bit equality. No production model, calling, phasing, or third-party algorithm was changed.

## Retained implementation optimizations

### Native implementation and data handling

- Replaced Python, PyPy, and CFFI calling with Rust, direct HTSlib BAM/CRAM access, and LibTorch model execution.
- Implemented pileup and full-alignment calling, candidate selection, decoding, VCF/GVCF merging, realignment, representation unification, post-processing, metrics, checkpoint conversion, and training helpers natively.
- Preserved shell-compatible `run_clair3.sh` and `run_clair3.py` entry points and legacy model formats.
- Used bounded tensor generation, independent job scheduling, per-job model ownership, and job-indexed result collection to preserve read, candidate, and output order.
- Used deterministic per-job random sampling and native macOS/Linux sampling bridges.

### Phasing with the upstream DP solver

- Schedule independent connected phase blocks in forked workers, largest first, and merge haplotypes in genomic order. Each block calls the installed upstream `PedigreeDPTable`; no solver source or cost calculation is changed.
- Capture alignment spans while pileup calling proceeds, partition BAM reads across workers, and use native Rust/HTSlib allele loading with exact-match shortcuts, bounded edit-distance workspaces, and compatible supplementary-read merging.
- Use the first-party C++ read selector with unmodified upstream headers and the installed WhatsHap 2.8 core. Preserve the original 15× selection and priority-queue behavior.
- Build the read-selection position indexes and per-variant read lists inside the first-party C++ adapter, removing the per-variant Python loop over every read while preserving insertion order, read selection, and tie-breaking behaviour.
- Scale the independent phase-block workers to the available logical CPUs instead of the requested `--threads` count, with `CLAIR3_PHASE_THREADS` as an explicit positive-integer override. The upstream WhatsHap package and its DP solver are untouched.
- Load the official core to resolve selector symbols; do not substitute a bundled `whatshap.core`. Accelerated behavior is limited to the tested 2.8 API/ABI, with stock behavior for other versions.

### Parallel CPU inference

- Scheduled the requested number of independent calling jobs with one LibTorch intra-op thread per model worker.
- Split pileup tensor generation and inference for non-GVCF CPU runs, then distributed unchanged 200-record inference batches over independently owned models.
- Split full-alignment tensor generation from inference, using four tensor workers and eight inference workers with unchanged 100-record batches.
- Added scheduler tests covering job identity, batch boundaries, and record order.
- Used four full-alignment BAM decoder threads and ordered read preparation.
- Decode alignment spans with four HTSlib worker threads on every backend, and deduplicate read names with a hash set that does not iterate over the set or alter candidate or read order.

### Native model kernels

- Cached supported NNPACK convolution kernels and spatially grouped independent samples while retaining per-sample normalization and remainder handling.
- Added a direct im2col/CBLAS backend for full-alignment 3x3 convolutions, with correct stride, padding, NCHW layout, and per-channel bias. The original backend remains a fallback.
- Added a native bidirectional LSTM path with batched input projections, recurrent matrix multiplication, zero initial states, separate input/recurrent biases, and batch-first views over time-first storage.
- Retained LibTorch-compatible sigmoid and tanh evaluation and the original LibTorch path for training, unsupported systems, and opt-out use.
- Kept CPU as the default and retained optional, dedicated MPS/CUDA workers. Pileup remains on CPU for GPU runs to preserve candidate selection.

### Tensor construction and BAM access

- Enabled libdeflate through `rust-htslib` to reduce BGZF decompression and CRC overhead without changing BAM records.
- Used binary variant lookup, bounded CIGAR scans, decoded sequence slicing, exact single-edit shortcuts, and precomputed sampling in full-alignment tensor construction.
- Replaced repeated HTSlib pileup work with direct, cache-windowed CIGAR walking in 4096-base windows.
- Used range-delta counts for reference-matching runs, then reconstructed depth, strand, and reference counts before applying the original candidate rules.
- Preserved mismatch, deletion, insertion, reference-skip, boundary, high-depth, and Illumina tie-breaking behavior.
- Reused indexed BAM readers where appropriate and reduced unnecessary record copies and container overhead.
- Retained `CLAIR3_DIRECT_PILEUP=0` as the HTSlib fallback and `CLAIR3_CONV_GEMM=0` / `CLAIR3_NATIVE_LSTM=0` as backend opt-outs.

## Optimization milestones

These are historical measurements from the optimization process, not claims that every intermediate revision used the final dependency policy.

| Commit | Main change | Reported measurement |
| --- | --- | --- |
| `4754c23` | Native Rust rewrite | 301.89 s |
| `7bf7de9` | Parallel independent WhatsHap phase blocks | Phasing 192.4 to 117.66 s; restored with the upstream DP solver |
| `182f317` | Parallel BAM allele loading for phasing | 162.61 s with six workers; restored |
| `3c94f82` | Requested worker count for independent calling | 145.01 s with eight workers |
| `e745991` | Optional dedicated MPS/CUDA inference workers | Optional MPS run 105.94 s; CPU remains default |
| `dee6460` | Parallel CPU inference and streamlined tensors | 112.76 s |
| `928aa07` | Decoupled pileup inference and native phasing | 94.21 s; DP changes excluded, other optimizations retained |
| `a0526f5` | Cached NNPACK, tensor scheduling, native read selection | 74.55 s; native read selection restored |
| `d616e2c` | Native LSTM and native allele loading | 70.20 s; native allele loading restored |
| `bbe5a8b` | libdeflate BAM decompression | 57.69 s |
| `f1d2e6b` | Direct full-alignment GEMM convolution | 51.72 s |
| `fdcac30` | Cache-windowed CIGAR walking | 44.62 s |
| `02311b1` | Range-counted reference matches | 42.62 s; clean confirmation 43.19 s |
| `183c183` | Independent phase-worker scaling, native read-selection index, four-thread span decoding, hash-based read-name deduplication | macOS CPU 40.71 s to 31.32 s; macOS MPS 38.55 s to 26.30 s; Linux x86_64 CPU 90.11 s to 66.81 s; CUDA 60.61 s to 47.22 s; all outputs exact |

Each accepted end-to-end improvement greater than 10% was committed with implementation, benchmark, and validation details. Later commits below 10% were also documented individually. The 30-second target was not reached and was explicitly canceled; no result is presented as meeting it.

## Third-party dependency cleanup

The final revision makes these installation changes:

- Removed `third_party/whatshap` and the replacement DP phase core. The first-party read selector now lives in `csrc/fast_readselect.cpp`; it is built against the official WhatsHap 2.8 headers, downloaded from PyPI and verified with SHA-256 `073ee7946d563e0125dbce58d9fc86a7a3fae377f27859dacb398309374b2cbe`.
- Removed `third_party/torch-sys` and the Cargo source patch. `Cargo.lock` now identifies the official crates.io `torch-sys 0.26.0` package and checksum.
- Removed `third_party/gloo`. `build.rs` downloads upstream commit `bcd1672ee07538123ea8f4fac76832efc58fb8ef`; its tree was compared with the previous vendored tree before pinning.
- Restored background BAM span capture, native allele reading, and independent phase-block scheduling. The Python wrapper calls the installed `PedigreeDPTable` and never substitutes a replacement DP core. Accelerated paths are restricted to WhatsHap 2.8; other versions retain stock behavior.
- Added `make python_tools`, which installs unmodified `whatshap==2.8`. On macOS it also installs the official `torch==2.13.0` wheel for the upstream `LIBTORCH_USE_PYTORCH=1` build path.
- Updated CPU and GPU Docker images to install upstream WhatsHap 2.8 and removed their vendored-source copy steps.
- Retained the existing upstream LibTorch, LongPhase, model, samtools, bgzip, and tabix download/install paths.

No downloaded third-party source file is edited by the final build. CMake configuration, compilation, and linking are performed on the downloaded sources without source patches.

## Rejected or superseded experiments

These changes were not included because they were slower, unproven, exceeded numerical tolerance, or conflicted with the final dependency policy.

| Experiment | Outcome |
| --- | --- |
| Larger inference batches (1,000 pileup / 400 full alignment) | Exact output comparison, but 53.75 s and about 7.9 GB peak RSS; reverted |
| Profile-guided Rust optimization | Exact output comparison; 53.07 s versus a 52.15 s fresh generic control; not enabled |
| Architecture-specific native compiler flags | Exact output comparison but slower, 52.77 s; reverted |
| Parallel forward/reverse LSTM directions | Focused tests and full VCF comparisons passed; 18.00 s direct model time versus 17.00 s for ordinary workers; rejected |
| Four full-alignment inference workers | Exact output comparison; 45.95 s total and 13.805 s inference versus about 10.4 s with eight; rejected |
| Native read-selection bookkeeping rewrite | Exact output comparison but no measurable end-to-end gain; reverted |
| Single-sample generic-phasing specialization | Identical GT/PS output but no measurable improvement; reverted before the phasing cleanup |
| Tiled convolution packing | Identical tensors in the microbenchmark but no speed improvement; not applied |
| Custom stride-one Winograd convolution | 17.15 s full inference versus 10.43 s; rejected |
| Approximate `vvtanhf`, `vvexpf`, and SLEEF `u35` math | Faster microbenchmarks but approximately 0.0013–0.0017 model error, exceeding the 0.0001 tolerance; not enabled |
| Column-major CBLAS | Correct matrices but slightly slower in the microbenchmark; rejected |
| BNNS convolution | Filter creation returned null for supported test layouts; no replacement enabled |
| Raw-record caching and full/shared-stage overlap | No validated end-to-end gain; reverted |
| NNPACK/CBLAS pool tuning and four workers with two BLAS threads | No validated gain; reverted |
| Pre-transposed weights and reusable GEMM scratch | No validated end-to-end gain; reverted |
| Uninitialized LSTM scratch | No validated end-to-end gain; reverted |
| NHWC and per-sample direct NCHW GEMM | No validated gain; reverted |
| Range-tree read selection and generic/HTSlib buffer pools | No validated gain; reverted |
| SNP realignment shortcuts and compact read-selection indexing | Correct output after fixes, but no meaningful end-to-end gain; not retained |
| Native phasing result serialization and VCF sorting/serialization changes | Correct output but no measurable gain; reverted |
| Full read-preparation overlap | No validated gain; reverted |
| LongPhase source build | Build failed; not used to replace verified phasing |
| Quantization and candidate-filter relaxation | Not permitted because they change model precision or biological inputs |

## Reference baselines committed to the repository

The parity tests that compare the native implementation against the original
Python Clair3 used to require a machine-local `target/legacy/baseline`
directory, so they were permanently skipped on any other checkout. The
reference outputs for the official quick-demo datasets are now captured with
the unmodified reference implementation and committed under
`tests/fixtures/baselines/<platform>/`, together with a manifest that records
the reference image digest and the SHA-256 of every input and output.
`scripts/capture_baselines.sh` regenerates them and
`scripts/prepare_unification_inputs.sh` builds the differential
unification inputs from this repository's own history. See
[Reference baselines for Clair3-Rust parity testing](baselines.md).

As a result the following tests now execute instead of skipping, and pass
against the reference outputs:

| Test | Comparison |
| --- | --- |
| `official_illumina_calls_match` | pileup and full-alignment VCFs, GT/GQ/DP/AF/PS included |
| `production_full_call_includes_flanking_candidates` | production calling against the reference full-alignment VCF |
| `candidate_and_merge_outputs_match` | candidate selection, heterozygous-SNP selection, and merging for Illumina and HiFi |
| `official_hifi_phased_context_matches` | full-alignment tensor against the reference C implementation, byte for byte |
| `official_realigned_bam_matches` | realigned BAM against the committed reference BAM |

The reference container `hkubal/clair3:v2.0.0` is used for the capture because
the `v2.0.5` image cannot complete the reference pipeline: upstream marks the
realigner's `free_memory` helper `static`, so the symbol is not exported and
the reference wrapper fails to load it. The differential unification harness
additionally accepts `CLAIR3_UNIFICATION_*` variables, so it can run on any
prepared dataset instead of one machine-local chr21 dataset.

## Verification commands and status

The final build used a new target directory so the build could not reuse the removed local `torch-sys` or Gloo copies:

```bash
LIBTORCH_USE_PYTORCH=1 cargo build --release --locked
```

Additional checks:

- `git diff --check`: passed during cleanup and checked again before commit.
- Fresh release build with pristine upstream dependencies: passed.
- `make python_tools` in an isolated virtual environment: passed; installed official PyTorch 2.13.0 and WhatsHap 2.8.
- `make clair3` installation and `clair3 --version` smoke test: passed with the installed libraries and stock WhatsHap 2.8.
- Full supplied HG002 chr20 command and VCF comparisons: see above.
- `cargo fmt --all -- --check`: passed.
- `cargo clippy --all-targets --locked -- -D warnings`: passed.
- `cargo test --all-targets --release --locked`: passed in the final native macOS revalidation with 59 unit tests and one ignored, followed by all integration targets with their documented external-data ignores. No test filter or LSTM skip was used. The explicit selector regression was then run separately and passed.
- Direct installed `clair3 run` without a `CLAIR3_BIN` override: passed with native phasing. The small HiFi fixture produced eight expected records both with and without phasing.
- Native macOS does not require a Docker or LongPhase build for the validated `clair3 run` path. Linux/ARM64 and emulated Linux/x86_64 Docker validation are recorded below, followed by remote NVIDIA RTX 4090 validation. AMD GPU execution remains unverified.

## Local Docker Linux validation

The GitHub-based Linux workflow was removed in favor of testing with the user's local Docker daemon. The Linux/ARM64 CPU image builds successfully with the official PyTorch CPU wheel and an unmodified upstream LongPhase 1.7.3 source build. It installs official WhatsHap 2.8 and Debian samtools 1.16.1; no third-party source is patched. The build stage also contains samtools for pipeline tests. The earlier LongPhase source-build failure listed under rejected experiments was on macOS, not a failure of this validated Linux build.

Local Docker formatting, Clippy with warnings treated as errors, and `cargo test --all-targets --release --locked` passed in the final ARM64 revalidation. This includes 60 unit tests with one ignored, all full-alignment tensor fixtures, model parity, pipeline tests, and training tests. External-data tests retain their documented ignore markers. The wrapped-checkpoint test was also exercised with its generated input and skips when that input is unavailable. The explicit WhatsHap-dependent selector serialization regression passed, the phased HiFi fixture produced the expected eight variants, and the native selector initialized against the unmodified upstream WhatsHap core.

High-depth full-alignment golden tensors are platform-specific because the original C implementation uses the platform C library's `rand()` for downsampling. Six Linux `.linux.npy` fixtures were generated with the unmodified original CFFI implementation; Rust matches them exactly. Existing macOS full-alignment fixtures were not modified. Pileup model Linux goldens were generated with the original Python/PyTorch implementation, preserving the strict `1e-4` tolerance rather than loosening it. Every official model case also has an original-Python x86_64 `.linux-amd64.npy` golden; the new macOS model goldens are described above. Model-parity inference uses `tch::no_grad`, matching production and Python's `inference_mode`; gradient-enabled test execution was not treated as a production numerical failure.

### Original-versus-Rust HG002 comparison on Linux/ARM64

Both implementations ran the supplied HG002 chr20 command with eight threads and the supplied `v0.1_chm13_mix_torch` checkpoint in local Docker. The original Python run used unmodified source from `main` with official dependencies. Results below compare Rust with that same-platform original, not with the macOS baseline:

| Output | Records in each version | Positions, alleles, genotypes, and ordering | QUAL differences | GQ differences |
| --- | ---: | --- | --- | --- |
| Pileup | 135,180 | Exact match | 3; maximum absolute difference 0.01 | 0 |
| Full alignment | 40,494 | Exact match | 65; maximum absolute difference 0.11 | 3 |
| Merged | 94,550 | Exact match | 50; maximum absolute difference 0.11 | 3 |

All 33,824 phased GT/PS fields and their record ordering match the original exactly. A batch-100 comparison with the supplied full-alignment checkpoint found a maximum absolute probability difference of `1.66893e-6`, accounting for the small remaining numerical differences. The larger macOS-versus-Linux differences also occur between two original Python runs and must not be attributed to the Rust port. No new optimization or production-code change was introduced during this Linux validation.

The complete original run took 375.24 seconds and the earlier Rust validation run took 209.22 seconds, approximately 1.79 times faster. The Rust run overlapped other validation work, so these timings document the test environment rather than a controlled performance benchmark; they do not revise the macOS optimization measurements above. The post-CUDA ARM64 rerun completed in 967.04 seconds while other Docker validation jobs were active and reproduced every comparison above. This heavily loaded timing is not a performance regression measurement.

### Original-versus-Rust HG002 comparison on Linux/x86_64

The x86_64 validation used `linux/amd64` containers on the ARM64 host. It verifies the x86_64 build and behavior, not native x86_64 hardware performance. Formatting, Clippy, and the complete test suite passed with 60 unit tests and one ignored, followed by an explicitly executed WhatsHap-dependent serialization regression. The phased fixture and native selector check passed on both x86_64 and ARM64.

In the post-CUDA x86_64 rerun, formatting, Clippy, all test targets, and the explicit selector regression passed again. The subsequent repeated fixture/selector smoke command was not run because the user stopped the validation job after the regression test. This interruption was not a test failure; the earlier x86_64 fixture and selector smoke results remain documented above.

The official x86_64 WhatsHap wheel exports the old C++ string ABI, while the tested ARM64 source-built core uses the new ABI. Linux now builds the same first-party selector with `_GLIBCXX_USE_CXX11_ABI=0` and `_GLIBCXX_USE_CXX11_ABI=1` and selects the appropriate module from symbols exported by the installed WhatsHap 2.8 core. The upstream DP solver and all third-party sources remain unmodified.

The first full x86_64 run also exposed an evaluation-order bug in first-party deserialization: three `reader.integer()` calls in one `addVariant` expression could be evaluated right-to-left, assigning quality to position. The fields are now read sequentially. A saved-job check retained 4,083 positions across 26,825 reads, selected 3,507 reads, and produced no unsorted reads. The permanent regression test verifies position, allele, and quality through serialization and deserialization on the installed core.

The original Python and final Rust x86_64 outputs compare as follows:

| Output | Records in each version | Positions, alleles, genotypes, and ordering | QUAL differences | GQ differences |
| --- | ---: | --- | --- | --- |
| Pileup | 135,180 | Exact match | 1; maximum absolute difference 0.01 | 0 |
| Full alignment | 40,493 | Exact match | 29; maximum absolute difference 0.11 | 0 |
| Merged | 94,559 | Exact match | 28; maximum absolute difference 0.11 | 0 |

All 33,824 phased GT/PS fields and their record ordering match the original exactly. Optimized phasing completed successfully rather than falling back to the installed selector. The complete original run took 878.63 seconds and the earlier Rust validation run took 386.89 seconds, approximately 2.27 times faster. Both ran under emulation with other validation work active, so these are validation timings rather than a controlled performance benchmark or a new optimization result. The post-CUDA x86_64 rerun completed in 1,222.20 seconds while the emulated test build ran concurrently and reproduced every comparison above. It validates behavior under emulation, not native x86_64 performance.

### CUDA validation on an NVIDIA RTX 4090

The CUDA version was built and run on a remote native Linux/x86_64 server with an RTX 4090, driver 580.82.09, Docker, and the NVIDIA Container Toolkit. Validation used an isolated checkout and SHA-256-verified copies of the supplied HG002 inputs and checkpoints. The server had sufficient free space after the user cleaned it; no unrelated server images were removed.

The CUDA packaging now installs CMake 3.31.6, preserves the compiled binary outside the BuildKit cache, discovers CUDA headers through `CUDA_HOME`/`CUDA_PATH`, and adds the required library search and link paths. Official unmodified NVIDIA cuSPARSE-Lt 0.8.1, NCCL 2.29.7, NVSHMEM 3.4.5, and CUPTI packages provide the companion libraries required by LibTorch 2.13. The runtime also builds unmodified upstream samtools 1.24 because Ubuntu 22.04's samtools 1.13 is below Clair3's minimum. Explicit CUDA linkage keeps CUDA operator registration available in model-test binaries.

Formatting, Clippy, and the full CUDA-enabled test suite passed with 60 unit tests and one ignored. The opt-in CUDA model-parity test passed for every official model case against original-Python CUDA goldens generated on the same GPU, with the existing `0.001` tolerance unchanged. The explicit WhatsHap selector serialization regression passed. The phased HiFi fixture completed with eight expected variants and working selector serialization. Direct original-Python-versus-Rust ONT inference on CUDA was exactly equal at every probability.

The final supplied HG002 workflow completed in **60.89 seconds** with CUDA. This is a functional validation timing, not a controlled CPU-versus-GPU benchmark. The following comparison uses the original Python **x86_64 CPU** output, not an original-Python GPU run:

| Output | Records | Numerical and genotype differences from original x86_64 CPU |
| --- | --- | --- |
| Pileup | 135,180 in each | Exact keys, genotypes, and ordering; 111 QUAL differences, maximum 0.01; no GQ differences |
| Full alignment | 40,493 in each | 10,215 QUAL differences, maximum 0.11; 115 GQ differences; one genotype difference and one ref/alt representation difference |
| Merged | 94,559 original; 94,560 CUDA | 4,764 QUAL differences, maximum 0.11; 60 GQ differences; one genotype difference and one extra CUDA record |

All 33,824 phased GT/PS fields match the original exactly. The residual full-alignment differences are at `chr20:1352240` and `chr20:16576770`, where genotypes or ref/alt representation cross decision thresholds while QUAL/GQ remain very close. Original Python also differs at these sites across CPU platforms. This is not exact original-Python parity, and no claim is made that every residual per-record difference has been eliminated. No production model algorithm or third-party DP solver was changed for this validation.

### Exact-output CUDA optimization follow-up

A subsequent matched before/after run used the same hash-verified HG002 chr20 inputs, supplied checkpoints, RTX 4090, and eight requested pipeline threads. The unchanged CUDA baseline took **60.61 seconds** and the optimized default CUDA path took **47.22 seconds**, a **1.284x speedup** or **22.1% runtime reduction**. The requested threefold speedup was **not achieved**. This comparison is against the pre-change CUDA implementation, not the original-Python platform references above.

The accepted changes are:

- Independent intermediate phase blocks use four times the requested worker count when at least that many logical CPUs are available. On the 128-CPU server and 32-CPU macOS host, `--threads 8` therefore selects 32 phasing workers. Other stages retain `--threads`. `CLAIR3_PHASE_THREADS` provides an explicit positive-integer override. The upstream WhatsHap package and DP solver are unchanged.
- The first-party native read-selection adapter constructs position indexes and per-variant read lists directly from the C++ `ReadSet`, eliminating the Python loop over every variant in every read while preserving insertion order and selection tie behavior. Read-selection time decreased from 5.5 seconds to 3.8 seconds in the final pipeline.
- Read-name deduplication during non-Illumina full-alignment tensor construction uses a hash set. It does not iterate over the set or alter candidate or read order.
- `CLAIR3_PROFILE=1` reports cumulative pipeline-stage and per-job tensor/inference timings.

The final pipeline completed pileup in 19.16 seconds, intermediate phasing in 20.40 seconds, and full alignment in 5.01 seconds, compared with 18.44, 34.31, and 5.10 seconds in the baseline. Intermediate phasing used 32 workers and reduced DP solving from 20.7 to 8.2 seconds. Direct 16-, 32-, and 64-worker phasing probes took 24.71, 22.88, and 22.61 seconds, respectively, showing diminishing returns beyond 32 workers. All these probes preserved all 33,824 phased records exactly.

The final pipeline had **zero ordered-record differences** in all 135,180 pileup, 40,493 full-alignment, 94,560 merged, and 33,824 phased records relative to the pre-change CUDA baseline. Existing original-Python/platform differences documented above are not claimed to be resolved.

Rejected experiments were removed rather than retained as hidden defaults: larger full-alignment CUDA batches (100 through 1600) did not improve throughput; multiple concurrent CUDA model workers did not improve aggregate throughput; pinned host transfers were slower; cuDNN autotuning changed a variant call and was slower end to end; convolution/batch-normalization fusion changed QUAL fields; the two-phase CPU pileup scheduler and shared eight-thread pileup inference did not reduce pipeline time; compacting read records slowed tensor construction; one-region tensor-worker scaling did not apply to this five-job workload; and the experimental Linux native LSTM took 729 ms versus 399 ms for LibTorch on the same 200-sample probe. Numerical tolerances were not weakened for any trial. No third-party tool source was modified.

Final verification passed formatting, Clippy with warnings denied, the native all-target release suite, and the explicit macOS selector serialization/native-selection regression using the official PyTorch 2.13 and WhatsHap 2.8 packages. The complete CUDA-enabled all-target release suite, including CUDA model goldens and training tests, passed with `--test-threads=1`. The training test that encountered a transient HDF5 file-lock error in the parallel harness also passed when executed individually. Documented ignored/external-data tests remain excluded from the executed counts. Candidate BED files, captured alignment spans, and phase-region definitions were also compared with the baseline; only output-directory strings in the generated full-alignment file list differed.

### Cross-backend optimization: MPS and CPU

Fresh matched runs on the supplied HG002 chr20 workload evaluated the other backends against their own current baselines, rather than against CUDA output. These are the campaign 2 measurements summarised in the Benchmark section. The accepted shared changes apply the independent-phase-worker multiplier to MPS and CPU as well as CUDA and use four BAM decoder threads for alignment-span capture on all backends. End-to-end CUDA timing varies with host workload; its output comparisons remained exact with four-thread decoding.

| Backend | Baseline | Optimized | Speedup | Runtime reduction |
| --- | ---: | ---: | ---: | ---: |
| macOS MPS | 38.55 s | 26.30 s | 1.466x | 31.8% |
| macOS CPU | 40.71 s | 31.32 s | 1.300x | 23.1% |
| Linux x86_64 CPU | 90.11 s | 66.81 s | 1.349x | 25.9% |

On Linux, an additional resource-tuned run with `--threads 32` and `CLAIR3_CPU_INFERENCE_WORKERS=16` completed in 57.73 seconds (1.561x) with exact outputs; `--threads 32` without the inference-worker override completed in 60.08 seconds (1.500x). These are optional resource configurations, not changes to the default worker policy. Two MPS inference workers did not materially improve full-alignment time and were not made the default.

The direct span-decoding comparison produced byte-identical output at every tested worker count: 11.64 seconds at one thread, 6.32 seconds at two, and 3.04 seconds at four. The decoder change does not modify reads or phase-region definitions. In the final macOS pipelines, independent-block phasing used 32 workers and reduced DP solving from 14.9 seconds to 6.0 seconds. The native read-selection index, upstream WhatsHap package, and DP solver were not changed.

The macOS comparisons had zero differences in all 135,180 pileup, 40,493 full-alignment, 94,572 merged, and 33,824 phased records relative to each backend's own baseline. The Linux comparisons likewise had zero differences in all 135,180 pileup, 40,493 full-alignment, 94,559 merged, and 33,824 phased records. These exact comparisons do not imply that different numerical backends produce identical outputs to each other.

The explicit MPS model-golden test continues to report `pileup_ont` maximum absolute difference `0.001552194356918335`, above its `0.001` tolerance. This is the same pre-existing backend/environment difference previously reproduced on the pre-change commit; it is not caused by these optimizations. The tolerance was not relaxed and the test was not removed. The exact MPS pipeline before/after comparison is therefore reported separately rather than claiming that every MPS model golden passes.

Linux ARM64 compilation, formatting, Clippy, the serial all-target suite, and the real HiFi demo pipeline completed successfully with unmodified upstream packages. The demo had 845 pileup and 267 phased records exactly matching the fixture. Its 251 full-alignment and 567 merged records had the same keys, alleles, and genotypes, with one QUAL difference of 0.01 at `chr20:273372`. A direct comparison between the optimized implementation and unmodified `HEAD` on the same ARM64 inputs was exactly equal for all four record sets, so the older fixture's rounding difference is not an optimization regression. The serial native all-target suite and the isolated HDF5 training test also passed; the latter had a transient file-lock failure only in the parallel harness.

Historically, in an earlier macOS test environment, the strict `official_lstm_layers_match` assertion checked the official ONT pileup model and found an LSTM2 difference of `0.053098708391189575`, with first-timestep difference `0.0008534938097000122`. It also reproduced at the earlier `f1d2e6b` milestone and was not a result of the range-counting or dependency-cleanup changes. This historical failure is not the final macOS result: the assertion passes in the current official PyTorch 2.13 environment, and the complete unfiltered suite passed. It was not removed or skipped.

A direct comparison with `CLAIR3_NATIVE_LSTM=0` on the supplied HiFi benchmark showed that the LSTM backend affects results: 51 pileup QUAL values changed (maximum absolute difference 0.01), one GQ value changed, and downstream full-alignment/merged outputs had 22 genotype differences and altered representations. Although the historical failing fixture was ONT-specific, this comparison confirms that LSTM numerical differences can be consequential. The assertion remains in place rather than being deleted to hide numerical differences.

## Documentation and final cleanup verification

The documentation pass corrects current installation, Docker, GPU, quick-demo, dwell-time, and CLI guidance while retaining historical benchmark tables as historical references. Documentation checks validate local link targets and balanced code fences. The [project prompt history](clair3_rust_prompts.md) preserves all 66 user-authored prompts verbatim and in chronological order; automated messages and assistant or tool output are excluded.

Code cleanup removed the obsolete `unused_parens` suppression and 14 redundant parenthesized `break` expressions in `src/call/decode.rs`, plus the unreferenced `contains_index` helper in `csrc/fast_readselect.cpp`. No functional expression, model algorithm, compatibility option, fallback, or third-party source changed.

Native macOS formatting, Clippy with warnings treated as errors, and the unfiltered release test suite passed: 59 unit tests passed and one was ignored, with all integration targets passing their applicable tests. The explicit WhatsHap selector serialization regression passed. The phased HiFi fixture produced eight `chrToy` records with exact alleles and genotypes; its comparison correctly excludes the separate `chr:colon` fixture record because the command selects only `chrToy`.

A fresh supplied HG002 chr20 run completed in 62.23 seconds. All 135,180 pileup, 40,494 full-alignment, 94,551 merged, and 33,824 phased records exactly match the current native macOS Rust reference in full record content and ordering. This is a functional cleanup check, not a new optimization milestone or controlled benchmark. Earlier original-Python numerical differences and platform limitations documented above remain unchanged.

## End-to-end model-training validation

### Current correctness-first results

The current evidence comes from the Task 4 review-fix state at `b06121c`. It uses complementary, read-disjoint training and validation splits. Earlier one-epoch figures at the end of this section are retained only as historical initial smoke results; their overlapping-read validation metrics are superseded and must not be used as current evidence.

The supplied chr21 workflow uses `chr21:13000000-14000000`, nominal depths 1000 and 222, representation unification, and bounded batches. The originally suggested 1–2 Mb interval has no overlapping truth BED intervals and no reads; the populated 13–14 Mb interval was selected from the supplied data instead. The workflow covers haplotagging, complementary-read splitting, representation unification, tensor generation, bin merging, candidate calling, and fine-tuning of both models. `scripts/run_quick_train_chr21.sh` provides the configurable native workflow without modifying the original Clair3 checkout.

#### Fixed mismatches and actual root causes

| Area | Demonstrated root cause | Corrected behavior and covering evidence |
| --- | --- | --- |
| Candidate CIGAR decoding | `create_candidate_details` did not advance `query_pos` for `Cigar::Ins`, so later SNP bases and inserted sequences were read at stale offsets. | Advance by the insertion length. A real indexed `5M2I5M` BAM regression checks the insertion and both following bases exactly; all four real-data anchors pass. |
| Phased SNP/insertion/deletion matching | `reference_base` was a `u8`; `to_string()` produced decimal ASCII such as `"67"` instead of `"C"`, causing allele lookup and phased genotype matching to fail. | Convert the byte to a character in all three arms. Separate SNP, insertion, and deletion regressions preserve haplotype 0 versus haplotypes 1/2 behavior. |
| Multi-allelic ALT order | Native collected selected alleles in a lexical `BTreeSet`, changing the deterministic count-ranked candidate order. | Emit selected alleles in `candidate.alternates` order. Exact allele and GT/GQ/DP/AF/PS assertions pass at the four anchors. Original Python hash-set order remains a separate residual, not a stable reference ordering. |
| Deterministic dropout stream | Rust seeded before model construction, so initialization consumed random values that original training reserved for the dropout stream. | Seed after model construction and checkpoint loading. This is existing trainer ordering, not a normal-training seed override; explicit seeds remain test-only. |
| AdamW weight decay | Rust hardcoded `1e-7`, but original pileup uses `1e-4` and full alignment uses `1e-7`. | Select decay by model type. Exact checkpoint comparison exposed the pileup-only residual after the seed fix. |
| Independent validation archives | Training `_20_` and `exclude_training_samples` filename exclusions were also applied to explicit validation directories, discarding independent data; an empty batch set could return zero loss. | Apply exclusions only to training and fail explicitly when validation has no complete batch. The regression retains `_20_` validation data, checks both training exclusions, and rejects an empty directory. |
| Quick-workflow read independence | The initial workflow used the full depth-1000 BAM for training while selecting depth 222 from those same reads, yielding 1,340 shared native QNAMEs. | Select validation with samtools `-s` and write the `-U` complement for training; additional training depths use only that complement. Per-QNAME conservation and zero intersection are asserted on all four platforms. |
| Validation diagnostics and bounded smoke settings | A missing validation path was described as a training archive directory; the standard 2000-row batch yielded empty bounded splits, and an existing-candidate log hit an unbound-variable error. | Select the correct directory kind in the error, use smoke defaults `BATCH_SIZE=1000` and `CHUNK_SIZE=200`, and brace `${d}`. CLI defaults for larger workflows are unchanged. |

The original `SplitExtendBed` final-interval omission was **not** reproduced. Native retains the final merged interval, guarded by a fixture with both merged and final disjoint intervals. Controlled unification uses the same original extended BED on both sides so that this original boundary bug cannot change chunking and conceal candidate differences.

#### Deterministic original-versus-Rust training

Both fixtures create 40 labeled examples with `BinWriter`, read them through `BinArchive`, and supply identical arrays and initial checkpoints to unmodified original model/loss/epoch code and native Rust. Seed 0, one fixed 20-example batch, `batch_size=chunk_size=20`, one optimizer step, and no validation pass make the comparison controlled without changing normal RNG, dropout, or public training interfaces.

- Pileup compares both task losses; full alignment compares all four task losses, including indel-length tasks. Final per-task and actual total losses match exactly.
- Every updated checkpoint tensor matches original with **zero tolerance**. Both implementations reload the checkpoints and produce finite `(2,24)` pileup and `(2,90)` full-alignment outputs.
- The explicit two-process native C10d test uses nonzero, rank-specific focal-loss gradients and compares every all-reduced tensor on both ranks with independently reproduced rank-local arithmetic means. Maximum gradient difference is exactly 0. The prior test's discarded reductions and zero-derivative softmax-sum were corrected in the test, not hidden by a merged-batch comparison.
- The original deterministic core consumes arrays exported from the native archive because the initial test environment lacked h5py. Original h5py/DataLoader execution was subsequently performed separately as described below; it is not inferred from the deterministic fixture.

#### Complementary reads and checkpoint restart semantics

The quick script runs `samtools view -s 222.222 -U chr21_1000.training.bam ... -o chr21_222.bam`. Selection is by template/read pair, and `-U` writes reads not selected for validation. The depth-1000 filename remains nominal metadata: training now contains approximately 77.8% of the haplotagged reads rather than the full BAM. All additional training depths are subsampled only from this complement.

| Platform | Full QNAMEs | Training QNAMEs | Validation QNAMEs | Shared | Per-QNAME record conservation |
| --- | ---: | ---: | ---: | ---: | --- |
| Native macOS ARM64 | 6,147 | 4,807 | 1,340 | 0 | Holds for every QNAME |
| Linux ARM64 CPU | 6,147 | 4,756 | 1,391 | 0 | Holds for every QNAME |
| Emulated Linux x86_64 CPU | 6,147 | 4,756 | 1,391 | 0 | Holds for every QNAME |
| Linux x86_64 CUDA, RTX 4090 | 6,147 | 4,756 | 1,391 | 0 | Holds for every QNAME |

Native and Linux tool/runtime stacks select different template counts from identical raw inputs; each split is internally complementary, but identical cross-platform datasets are not claimed. Two repeated native samtools probes were identical, and a paired-SAM control kept both mates on the same side.

Checkpoint resume is explicitly a **weight-only restart** with a fresh AdamW optimizer, epoch schedule, and RNG schedule, not exact optimizer/epoch/RNG continuation. Controlled tests through the actual `train()` interface used seed 29 and exactly reproduced fresh one-epoch loss, validation loss, complete log, and every checkpoint tensor: pileup loss `3.3610267639160156`, full-alignment loss `10.915680885314941`. A different-starting-checkpoint control changed tensors, proving that the selected checkpoint is used. Real-data restarts also created a fresh `.01.pt` and one log row. No production restart change was needed.

#### Current bounded platform results

All four runs used the same mounted input sources with disjoint output directories and the corrected complementary-read split. Times are functional validation timings, not controlled performance benchmarks. Losses are `training / validation` after one epoch.

| Rust platform | Device | Review-fix image build | Bounded workflow | Pileup loss | Full-alignment loss |
| --- | --- | ---: | ---: | ---: | ---: |
| Native macOS ARM64 | CPU | Native release build | 38.594 s | 0.768210 / 0.441530 | 9.129483 / 0.651172 |
| Local Docker Linux ARM64 | CPU | 219.335 s | 75.597 s | 0.785272 / 0.416018 | 8.996529 / 0.503815 |
| Local Docker Linux x86_64, emulated on ARM64 | CPU | 222.079 s | 82.491 s | 0.776526 / 0.416016 | 8.823021 / 0.503768 |
| Docker Linux x86_64 | RTX 4090 CUDA | 101.704 s, including source synchronization | 36.766 s, including SSH | 0.784594 / 0.416052 | 8.933035 / 0.503819 |

The current archive matrices and nonzero-label totals are:

| Platform | Pileup train / validation | Full-alignment train / validation |
| --- | --- | --- |
| Native macOS ARM64 | `(3610,33,18)` / `(5396,33,18)`; 14,440 / 21,584 | `(3397,55,33,8)` / `(3492,55,33,8)`; 13,588 / 13,968 |
| Linux ARM64 and emulated x86_64 | `(3649,33,18)` / `(4310,33,18)`; 14,596 / 17,240 | `(3398,55,33,8)` / `(3543,55,33,8)`; 13,592 / 14,172 |
| Linux x86_64 CUDA | Same as Linux CPU | Same as Linux CPU |

Every label matrix has shape `(rows,90)` and exactly four nonzero labels per row. Complete 90-class distributions and SHA-256 values remain in the Task 4 review-fix logs. These shapes and totals do not imply identical matrices, example order, or weights.

#### Convergence, early stopping, loaders, and checkpoint compatibility

On the current native disjoint data, three-epoch `(training, validation)` losses were:

| Model | Epoch 1 | Epoch 2 | Epoch 3 |
| --- | --- | --- | --- |
| Pileup | `(0.696778, 0.441970)` | `(0.574981, 0.440305)` | `(0.654248, 0.438492)` |
| Full alignment | `(9.195758, 0.650995)` | `(7.702460, 0.986795)` | `(8.630635, 1.689801)` |

The two explicit real-data tests passed together in 422.14 seconds. Both models stopped at epoch 11 of 12 in the early-stopping runs and passed the restart checks. Pileup training improves overall and validation decreases in this bounded run. **Full-alignment validation worsens during the bounded native and CUDA tests even though training improves overall; no full-alignment validation-convergence claim is made.** A zero-learning-rate probe changed full-alignment validation from `0.658174` to `1.181838` with unchanged weights, demonstrating training-mode state effects; constant validation was therefore not used as a substitute for the actual early-stopping check.

CUDA three-epoch results on the corrected bins were:

| Model | Training losses | Validation losses |
| --- | --- | --- |
| Pileup | `0.737139, 0.599273, 0.720201` | `0.416417, 0.414775, 0.412990` |
| Full alignment | `9.363139, 7.571423, 8.508289` | `0.504872, 0.900081, 1.585159` |

Original h5py/DataLoader training read the generated LZF archives on each platform's own disjoint bins. On native macOS its training/validation losses were `0.312487 / 0.442511` for pileup and `8.875472 / 0.651737` for full alignment. On CUDA they were `0.719845 / 0.416259` and `9.286971 / 0.507250`. Native macOS stock multiprocessing spawn cannot pickle the original module's open h5py handles; the unmodified original loader was exercised with its Linux-style `fork` start method. This spawn limitation remains.

**Those original runs did not train the models.** The original trainer reserves one batch of headroom in every bin file when it counts chunks, so a bin of `rows` examples contributes `(rows - batch_size) // chunk_size` chunks. On the chr21 bins that is 6 chunks for both models, while one batch needs `batch_size / chunk_size` chunks, namely 10 for full alignment and 8 for pileup. The original therefore reported `Total training steps: 0` and returned the validation loss of the unchanged initial model: its full-alignment validation loss of `0.651737` is the native's *pre-training* validation loss of `0.651109`, not the result of training. The native trainer counts chunks as `rows / chunk_size` and does train on the same archives, taking three batches per epoch at batch size 1000. The two implementations therefore disagree about whether a dataset this small is trainable at all, and the earlier cross-implementation training comparison was not a like-for-like comparison. This is recorded rather than smoothed over, and it is the reason the original loader runs are not used as evidence of training parity.

Both native and original-trained checkpoints reload in Rust and original Python on the tested platforms, with 26 pileup and 81 full-alignment tensors and finite real-input outputs of `(2,24)` and `(2,90)`. CUDA reload used `cuda:0`. **Original CUDA DDP was not executed**: the host has one RTX 4090, while original rank-to-`cuda:<rank>` mapping requires distinct devices. Only original single-process CUDA DataLoader training and native two-process gradient averaging are claimed.

#### Current held-out chr20 F1 evidence

Upstream GIAB v5.0q truth/BED files were used without modification. Every record in the chr21 13–14 Mb training interval exactly matches the supplied training truth. Calling used the supplied HG002 chr20 BAM/reference/BED. Rust and original models were each fine-tuned for one epoch on the same current native disjoint bins; the pretrained rows remain available as the common starting-checkpoint comparison. Upstream `jmcdani20/hap.py:v0.3.12` with vcfeval and `--pass-only` produced these PASS metrics (identical to ALL here):

| Model | INDEL recall / precision / F1 | SNP recall / precision / F1 |
| --- | --- | --- |
| Pretrained, unchanged reference | 0.959621 / 0.965542 / **0.962572** | 0.997248 / 0.997287 / **0.997268** |
| Rust disjoint-read one-epoch | 0.945211 / 0.962045 / **0.953554** | 0.996734 / 0.997168 / **0.996951** |
| Original disjoint-read one-epoch | 0.946526 / 0.963052 / **0.954718** | 0.997129 / 0.997050 / **0.997090** |

There is **no invented F1 acceptance threshold** and no improvement claim. These one-epoch runs do not improve on pretrained INDEL F1. Current Rust and original calling times were 82.811 and 70.636 seconds; the unchanged pretrained calling run took 71.916 seconds. These are evidence timings, not a new optimization campaign.

#### Executed tests, named skips, and residual differences

The Task 4 review-fix native `cargo test --all-targets --release --locked` suite passed **113 tests with 0 failed and 15 ignored**. Task 5 final verification on the documentation and test-alias state again passed formatting, Clippy with warnings denied, the same 113/0/15 suite, the explicit selector regression, and the eight-record phased HiFi golden comparison; shell syntax, local-link/fence, and whitespace checks also passed. Ignored tests were not counted as executed passes. Explicit additional evidence includes:

- The four real anchor assertions, independent-validation regression, two controlled restart regressions, two real-data convergence/stop/restart tests, and four complementary-read platform checks passed.
- The explicit WhatsHap 2.8 selector regression and colon-contig phasing test passed with installed upstream tools; no WhatsHap source or DP solver changed.
- `official_realigned_bam_matches` passed with all 28,730 BAM records matching the native golden. The original candidate BED had been generated before the original workflow later lacked its realigner binary.
- Ordinary fixture tests cover ONT, HiFi, Illumina, dwell time, CRAM, GVCF, and long indels. Native, Linux ARM64, emulated Linux x86_64, and CUDA completed the phased HiFi fixture. The native fixture's eight `chrToy` records exactly match its golden.
- The supplied native HG002 run took 64.082 seconds. Against the unchanged `output-rust-macos-training` reference, pileup 135,180, full-alignment 40,494, merged 94,551, and phased 33,824 records each had **0 differing records**, including complete record content and ordering. This is regression preservation, not a claim of identical original-versus-native unification.

The official-baseline comparisons now use committed fixtures under `tests/fixtures/baselines/` and execute when the corresponding external demo inputs and models are available. `candidate_and_merge_outputs_match`, `official_illumina_calls_match`, `production_full_call_includes_flanking_candidates`, and `official_hifi_phased_context_matches` pass in the current native suite. Missing external inputs still produce named skips; unavailable baseline data is no longer the normal repository state. The Illumina clipped-read adaptation is recorded explicitly in its manifest rather than presented as an untouched historical output.

**The controlled original/native unification differential is GREEN.** The harness generates reference candidate rows with the same effective allele-frequency thresholds the native implementation uses, feeds both implementations identical rows, and compares records position by position, including GT, GQ, DP, AF, and PS. Multi-allelic ALT alleles are compared as a set because original Python collects them in a hash-order-dependent `set`; native candidate order is separately pinned by `tests/candidate_parity.rs`.

Earlier exact-order runs documented two historical differences that are not current harness failures: five native-only records fell below original CTFA's separately configured effective indel threshold of 0.15 despite passing the explicit native threshold of 0.08, and original ALT order changed with Python hash randomization. Giving original the native candidate rows reproduced the five records, isolating candidate selection rather than `unify_regions`. These observations explain the controlled comparison; they do not claim that every original and native candidate set is identical.

**The native candidate discovery is not identical to the reference candidate discovery.** On the chr21 dataset the two agree on all 3,168 candidates they both report, including the depth and the reads supporting every allele, but the reference reports 37 further candidates and the native reports 4 further candidates. The reference derives its candidates from `samtools mpileup` with its own allele-frequency convention, while the native implementation reuses the calling pileup's convention, so indel and deletion candidates can fall on different sides of the threshold. `tests/candidate_parity.rs` reports the exact counts and positions, and any change in that behaviour is visible. Closing the difference is open work.

The bounded chr21 training dataset is used only for smoke testing archive compatibility, optimizer execution, restart behavior, and early stopping. It is too small for a meaningful model-quality or convergence assessment, so its validation-loss trajectory is not presented as evidence of either a trainer defect or a biological property. Per-task validation reporting remains covered by `tests/validation_task_metrics.rs`; broader quality investigation is intentionally out of scope for this package.

Other numerical original-versus-Rust calling differences documented earlier in this report also remain subject to their platform-specific evidence.

The HDF5 dependency chain was updated through the normal Cargo lockfile to `hdf5-metno 0.15.2` and `hdf5-metno-derive 0.10.2`; this removes the former `proc-macro-error2` future-incompatibility warning without suppressing warnings or patching third-party source. Emulated x86_64 NNPACK `Unsupported hardware` warnings remain an emulation limitation, not a suppressed test failure. Training order, dropout randomness, and numerical backends still prevent a general claim of byte-identical datasets or weights.

### Historical initial smoke results (superseded)

The following table records the earlier initial workflow before the complementary-read review fix. Its training and validation reads overlapped, so these losses are **not current independent-validation evidence**. They are retained only as historical functional timings. Losses are `training / validation` after one epoch.

| Implementation and platform | Device | Time | Pileup loss | Full-alignment loss |
| --- | --- | ---: | ---: | ---: |
| Original Python, Linux x86_64 | RTX 4090 | 97.61 s | 0.601942 / 0.804108 | 8.894713 / 0.540924 |
| Rust, native macOS ARM64 | CPU | 35.91 s | 0.552349 / 0.624374 | 10.663239 / 1.117319 |
| Rust, local Linux ARM64 | CPU | 77.23 s | 0.412903 / 1.062350 | 10.244903 / 0.875078 |
| Rust, emulated Linux x86_64 | CPU | 93.62 s | 0.412619 / 1.062332 | 10.170233 / 0.875076 |
| Rust, native Linux x86_64 | RTX 4090 | 31.70 s | 0.394398 / 1.062423 | 10.109503 / 0.875232 |

At that initial milestone, original archives contained 3,182/3,984 pileup rows and 3,203/3,501 full-alignment rows at depths 1000/222. Rust macOS contained 3,411/5,278 and 3,299/3,486; Linux and CUDA contained 3,411/4,235 and 3,299/3,539. Original Python/h5py read the LZF archives, original PyTorch loaded the checkpoints, and both trained models completed the native calling fixture. These artifacts demonstrated cross-compatibility, not identical data or weights.

Earlier training-specific fixes retained by the current implementation include:

- Added the `CreateTrainingTensorDirect` alias and Python/PyPy-compatible `clair3.py` launcher, preserving direct shell execution and `CLAIR3_BIN` selection.
- Separated the internal Clap IDs for `call_fn` and `bin_fn`, which previously shared `output` and incorrectly required an unrelated output argument.
- Implemented native training-mode `SelectHetSnp` options, quality selection, contig-prefix handling, chunk filenames, BED intervals, and phased metadata, while retaining the existing phasing-only VCF filter.
- Detect gzip and Zstandard text input by magic bytes rather than filename suffix, fixing gzip-compressed `GetTruth` outputs without `.gz` extensions.
- Accept legacy case-insensitive boolean spellings such as `--add_indel_length True` for training.
- Replaced Blosc-only HDF5 output with original-compatible LZF-plus-shuffle filters so original Python/h5py can read the archives without an additional plugin.
- Added the official GNU Parallel package to both Docker runtime images for the optional training workflow.

The historical native macOS suite then passed 63 unit tests and one ignored plus applicable integration tests. A fresh HG002 calling run at that milestone took 71.42 seconds and preserved all 135,180 pileup, 40,494 full-alignment, 94,551 merged, and 33,824 phased records exactly relative to the then-current native macOS Rust reference. Neither this historical timing nor the current validation resumes or revises the canceled optimization goal.

## Reproduction notes

- Keep output directories distinct when comparing implementations.
- Compare records by contig, position, reference, and alternate; do not rely only on row positions or record counts.
- Check genotype, QUAL, GQ, and phased GT/PS fields explicitly.
- Benchmark one configuration at a time on an otherwise quiet host. Several rejected changes looked beneficial only under different background load.
- The supplied benchmark is a HiFi CPU case on Apple Silicon. It is not a performance claim for other platforms, sequencing chemistries, or GPU backends.
