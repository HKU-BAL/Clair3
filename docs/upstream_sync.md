# Keeping `clair3-rust` current with upstream `main`

The `clair3-rust` branch replaces the calling, tensor, training, checkpoint and
metrics implementations with native Rust. Upstream `main` continues to evolve
independently, so the branch is a **fork of the implementation, not of the
project**: every upstream change that touches a behaviour the branch
re-implements must be ported, not inherited.

This document is the procedure for the next synchronisation. It exists because
the merge of upstream `main` into `clair3-rust` at commit `685bc4f` cost about
as much as a small feature: the port was not the expensive part, the
re-validation was. Writing the procedure down is what makes the next one cheap.

---

## 1. Decide whether an upstream change needs a native port

For each upstream commit, ask which side of the boundary it falls on.

| Upstream change | Action on this branch |
| --- | --- |
| A new CLI option or a new pipeline stage | Port to `src/cli.rs` and the relevant `src/pipeline/` module. The launcher stays shell-compatible. |
| A change to the calling algorithm, candidate selection, decoding, phasing inputs or output fields | Port to the native implementation **and** regenerate the affected reference baselines. |
| A change confined to the original Python/C runtime | Usually nothing, because that runtime is not the branch's pipeline. Read the diff anyway: a bug fix there may be a bug the native code also has. |
| A change to documentation, release notes, model downloads, or reference data such as the PAR BED | Take the upstream file unchanged. |
| A performance optimisation in the original C code | Review it; do not port it mechanically. The native implementation is a different implementation and its bottlenecks differ. Record in `docs/rust_optimization.md` why it was or was not adopted. |

The rule of thumb: **port behaviour, not code.** An upstream optimisation is a
hint about where the cost is, not a patch to apply.

## 2. Perform the merge on the branch, never on `main`

```bash
git fetch origin
git checkout clair3-rust
git status --short            # must be clean
git merge origin/main
```

Do not rebase `clair3-rust` onto `main`, and do not push to `main`. The branch
history is the evidence trail for the publication and for the baselines.

Record the exact upstream commit being merged and the pre-merge branch commit:

```bash
git log -1 --format='%h %s' origin/main      # e.g. 7974945
git log -1 --format='%h %s' HEAD             # e.g. a397484
```

Both belong in the merge commit message and in the
[optimization and verification report](rust_optimization.md).

## 3. Port, and write the regression tests before accepting the port

Each ported behaviour needs a test that would fail without it. The
`--gender`/`--par_regions_bed` port, for example, added genotype regressions for
male X/Y haploid-precise calling, PAR diploid exceptions, female Y-contig
exclusion, and the precedence of the global haploid flags over `--gender`.

The reason is not coverage. It is that the next upstream merge will change this
code again, and the tests are the only thing that tells the next merger whether
they broke it.

## 4. Regenerate baselines only for the affected comparisons

The committed reference outputs under `tests/fixtures/baselines/` were captured
with the unmodified reference implementation (`hkubal/clair3:v2.0.0`). They
change **only** when the upstream change changes the expected output.

- Regenerate with `scripts/capture_baselines.sh`; see the
  [reference-baseline guide](baselines.md).
- If a baseline record changes, keep the old hash and the upstream provenance in
  that platform's `manifest.json`, so the change is auditable rather than
  silently rewritten.
- Do not regenerate baselines as a way of making a failing comparison pass. A
  baseline that changes without an upstream justification is a regression, not a
  fixture update.

## 5. Re-run the full validation, not just the changed tests

Minimum gate before the merge is accepted:

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
cargo test --all-targets --release --locked
scripts/capture_baselines.sh --verify-only     # fixtures still complete
```

Then the real-data comparisons, on every platform the branch claims:

- macOS ARM64 (native), Linux ARM64 (container), Linux x86_64 (container), and
  CUDA on the configured NVIDIA host.
- The supplied HG002 chr20 workflow, compared against the **pre-merge branch
  commit**, not only against the original implementation. That isolates what the
  merge changed from what the rewrite changed.
- The bounded training workflow (`scripts/run_quick_train_chr21.sh`), because
  training is where the representation and archive-format differences surface.

For the `--gender` and clipped-read merge this comparison showed: all pileup
records identical, every full-alignment and merged key, genotype, quality and
record order retained, and 61 full-alignment and 33 merged records differing only
in the DP/reference-AD/AF metadata that the upstream correction targets. That is
the form the next merge should also be reported in.

## 6. Record the result

Update, in the same commit or the immediately following one:

- `docs/rust_optimization.md` → *Upstream main synchronization*: the upstream
  commit, the pre-merge branch commit, what was ported, what was deliberately not
  ported, and the measured comparison.
- `README.md` → the options list and any new user-visible behaviour.
- `docs/rust_quick_test.md` if a new check is now expected to pass.
- Any upstream documentation that came with the change, taken unchanged.

## 7. What a clean merge should be able to state

1. Which upstream commit was merged, and which branch commit it was merged onto.
2. Which upstream behaviours were ported, with the tests that pin them.
3. Which baselines changed, and the upstream justification for each change.
4. The measured output comparison against the pre-merge branch, by record class.
5. What was not ported, and why.

If any of those is missing, the merge is not finished.

---

## Worked example

The `685bc4f` merge of upstream `main` at `7974945` into `clair3-rust` at
`a397484`:

- Ported `--gender` and `--par_regions_bed` to `src/cli.rs`, `src/pipeline/run.rs`
  and `src/pipeline/merge.rs`, with the sex-chromosome genotype regressions.
- Ported the deletion-breakpoint clipped-read correction to
  `src/tensor/full_alignment.rs`, excluding uninformative clipped reads from
  reference DP/AD/AF metadata while leaving the tensor AF channel unchanged.
- Updated the one affected Illumina baseline record, keeping its original hash
  and upstream provenance in `tests/fixtures/baselines/ilmn/manifest.json`.
- Converted `Dockerfile.amd` to build the native executable against upstream ROCm
  PyTorch wheels, and recorded that the ROCm path is linted but not
  hardware-validated.
- Reviewed the upstream C allocation and likelihood-cache optimisations without
  porting them to the independent Rust implementations.
- Accepted the merge only after formatting, Clippy, the full native suite, the
  baseline verification and the direct pre-merge HG002 comparison had passed.
