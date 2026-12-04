# Clair3 GPU quick start guide

Clair3 supports CUDA for calling and training on Linux, ROCm through LibTorch's CUDA-compatible device interface, and Metal Performance Shaders (MPS) for calling on Apple Silicon. The implementation is native Rust; core calling and training do not require Python or TensorFlow. WhatsHap phasing uses Python 3 and the unmodified upstream `whatshap==2.8` package.

## NVIDIA Docker

Install the [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html), then build the image:

```bash
docker build -f Dockerfile.gpu -t clair3-gpu .
docker run --rm --gpus all --entrypoint nvidia-smi clair3-gpu
```

Run a variant-calling job with an absolute input and output path:

```bash
INPUT_DIR="[YOUR_INPUT_FOLDER]"
OUTPUT_DIR="[YOUR_OUTPUT_FOLDER]"
THREADS=8
MODEL_NAME="[YOUR_MODEL_NAME]"

docker run -it --gpus all \
  -u $(id -u):$(id -g) \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  clair3-gpu \
  --bam_fn=${INPUT_DIR}/input.bam \
  --ref_fn=${INPUT_DIR}/ref.fa \
  --threads=${THREADS} \
  --platform="ont" \
  --model_path="/opt/models/${MODEL_NAME}" \
  --use_longphase_for_intermediate_phasing \
  --use_gpu \
  --device="cuda:0" \
  --output=${OUTPUT_DIR}
```

The image contains the Rust executable, LibTorch, Gloo, LongPhase, and the unmodified upstream WhatsHap 2.8 Python package. PyPy and TensorFlow are not installed. The entry point supplies the `run` subcommand automatically.

## AMD ROCm Docker

`Dockerfile.amd` builds the native Rust executable against AMD's ROCm PyTorch distribution. Select the GPU architecture with `GFX_ARCH` (`gfx942` for MI300X or the default `gfx950` for MI350X/MI355X), then run with the ROCm devices passed through:

```bash
docker build -f Dockerfile.amd --build-arg GFX_ARCH=gfx942 -t clair3-rocm .
docker run --rm --device=/dev/kfd --device=/dev/dri --group-add=video \
  clair3-rocm --bam_fn=/data/input.bam --ref_fn=/data/ref.fa \
  --threads=8 --platform=ont --model_path=/opt/models/MODEL_NAME \
  --use_gpu --device=cuda:0 --output=/data/output
```

ROCm PyTorch uses `cuda:N` device names; CPU remains the default.

**Verification status of the ROCm path, stated precisely.** The `Dockerfile.amd` configuration has been linted, and its package selection follows the upstream AMD PyTorch distribution without local patches. That is the extent of the validation: the image has **not** been built end to end in this environment, and it has **never** been executed on AMD hardware. No AMD correctness, compatibility or performance claim is made. Emulation is not a substitute for a ROCm device, because the failure modes that matter — kernel support, numerical behaviour and device selection — only appear on real hardware. Treat the file as a starting point that needs a build-and-run check on an Instinct host before it is relied on.

## Build locally on Linux

Install Rust 1.88.0 or newer, CMake 3.26 or newer, a C++20-capable C/C++ compiler, and samtools. Download a CUDA 12.9 LibTorch distribution and set `LIBTORCH` to its root directory. Build the native executable with CUDA support:

```bash
git clone --branch clair3-rust --single-branch https://github.com/HKU-BAL/Clair3.git
cd Clair3
export LIBTORCH=/path/to/libtorch
cargo build --release --locked --features cuda

./target/release/clair3 run \
  --bam_fn=input.bam \
  --ref_fn=ref.fa \
  --threads=8 \
  --platform=ont \
  --model_path=/path/to/model \
  --use_gpu \
  --device="cuda:0" \
  --output=output
```

`--device` accepts a CUDA device such as `cuda:0`. The default when `--use_gpu` is enabled without an explicit device is `cuda:0`. An explicit `--device=mps` or `--device=cuda:N` selects that device even without `--use_gpu`; CPU remains the default when neither option is supplied.

## Apple Silicon

Install Rust, CMake, a C++20-capable C/C++ compiler, Python 3, pip, and samtools. `make python_tools` installs the official PyTorch 2.13 and WhatsHap 2.8 distributions without local modifications. The build uses the upstream `LIBTORCH_USE_PYTORCH=1` path. The Apple Silicon wheel requires macOS 14 or newer. Intel Macs need a compatible local LibTorch through `LIBTORCH`, because official PyTorch 2.13 macOS wheels are ARM64-only:

```bash
git clone --branch clair3-rust --single-branch https://github.com/HKU-BAL/Clair3.git
cd Clair3
make python_tools
LIBTORCH_USE_PYTORCH=1 cargo build --release --locked

./target/release/clair3 run \
  --bam_fn=input.bam \
  --ref_fn=ref.fa \
  --threads=8 \
  --platform=ont \
  --model_path=/path/to/model \
  --device="mps" \
  --output=output
```

LongPhase can be built with `make longphase` using an OpenMP-capable compiler. Apple Clang does not provide this by default; install GCC and select it with `LONGPHASE_CC` and `LONGPHASE_CXX` if needed. WhatsHap is optional for ONT and HiFi; LongPhase is used when WhatsHap is unavailable. Illumina phasing uses WhatsHap, or can be disabled with `--no_phasing_for_fa`.

CPU is the default backend. With `--device=mps` or `--device=cuda:N`, full-alignment inference runs in dedicated GPU workers, with each model created and used in the same thread. Pileup remains on CPU to preserve candidate selection, and tensor generation remains parallel on CPU. GPU execution is optional; no GPU-specific runtime is needed for the default CPU pipeline. Supported CPU builds reuse cached NNPACK kernels and spatially batch eight independent samples for supported 3x3 full-alignment convolutions. Small batches, other layers, and unsupported systems use ordinary LibTorch inference. BAM decoding uses bounded background thread pools. GPU numerical behavior is platform-dependent; see the [CUDA validation and measured output differences](rust_optimization.md#cuda-validation-on-an-nvidia-rtx-4090) before using it as a parity reference.

For pipelines using the default intermediate WhatsHap phasing, independent phase blocks use four times the `--threads` worker count when at least that many logical CPUs are available. Other stages retain the requested `--threads` count. Set `CLAIR3_PHASE_THREADS` to a positive integer to choose the intermediate phasing worker count explicitly. Capturing alignment spans for these independent regions uses four BAM decoder threads on CPU, MPS, and CUDA. The native read-selection adapter and WhatsHap's installed package use the same selection and phasing decisions; the upstream package and DP solver are not patched. Set `CLAIR3_PROFILE=1` to print cumulative pipeline-stage and per-job tensor/inference timings without changing calls.

For an opt-in CUDA model-parity check on an NVIDIA host, run:

```bash
CLAIR3_TEST_CUDA=1 cargo test --release --locked --features cuda \
  --test model_parity
```

The CUDA goldens are generated by the original Python/PyTorch models on an RTX 4090, not copied from CPU outputs. The comparison retains the existing `0.001` CUDA tolerance and exercises actual CUDA tensor operations. CPU remains the default backend.

On the supplied HG002 chr20 workload, a matched before/after comparison on an RTX 4090 with eight requested threads reduced the runtime from 60.61 s to 47.22 s, a 22.1% reduction, with byte-identical outputs. The change is the independent-phase-worker multiplier, the first-party read-selection index, and four-thread alignment-span decoding; the requested threefold speedup was not reached. The same optimisation group reduced the macOS CPU runtime from 40.71 s to 31.32 s, the macOS MPS runtime from 38.55 s to 26.30 s and the native Linux x86_64 CPU runtime from 90.11 s to 66.81 s, each with identical outputs.

## Distributed training

Native training uses C10d and does not require `torchrun` or Python. Start one process per rank with the standard distributed environment variables:

```bash
RANK=0 WORLD_SIZE=2 LOCAL_RANK=0 MASTER_ADDR=127.0.0.1 MASTER_PORT=29500 \
  clair3 Train --bin_fn /path/to/bins --ochk_prefix /path/to/output/pileup --pileup
RANK=1 WORLD_SIZE=2 LOCAL_RANK=1 MASTER_ADDR=127.0.0.1 MASTER_PORT=29500 \
  clair3 Train --bin_fn /path/to/bins --ochk_prefix /path/to/output/pileup --pileup
```

For single-process training, CUDA is selected when available unless `--device=cpu` is specified; use `--device=cuda:0` to select CUDA explicitly. Distributed mode selects CUDA by local rank.

Distributed training was validated on a host with two RTX 3090 devices: rank 0 on GPU 0 and rank 1 on GPU 1, with identical staged archives. Both ranks reported the same pileup training and validation losses (0.723309 and 0.442566) and the same full-alignment losses (8.884336 and 0.583239), both completed one epoch, both wrote logs and checkpoints, and both resulting checkpoints reloaded on CUDA. Upstream NCCL emitted a warning at process-group shutdown; no operation failed and no output was missing. NCCL requires a distinct visible GPU for each rank; two ranks sharing one GPU are rejected by upstream NCCL with `Duplicate GPU detected`, so single-GPU CUDA training is not a substitute for multi-GPU distributed validation. Use an appropriate GPU index and distributed backend for the target system. Gloo is downloaded from pinned upstream commit `bcd1672ee07538123ea8f4fac76832efc58fb8ef` and built automatically by the default feature set, without source patches. MPS is supported for calling, but MPS training has not been validated.
