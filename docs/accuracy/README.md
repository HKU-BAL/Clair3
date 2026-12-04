# Accuracy evidence

These files are the `hap.py` output that backs the accuracy claim in
[the accuracy evaluation](../accuracy_evaluation.md) and in the manuscript
(Table 9 of `docs/bioinformatics_submission.md`).

- `macos/happy-original.summary.csv` and `macos/happy-rust.summary.csv` — the
  hap.py summary for the original Python implementation and for this branch,
  evaluated against GIAB HG002 GRCh38 v5.0q on chr20 on native macOS ARM64.
  The two files are **byte-identical** (MD5 `456185eb26460eec0122e3ccb029b26f`).
- `macos/happy-original.extended.csv` and `macos/happy-rust.extended.csv` — the
  corresponding extended reports, also byte-identical.

The native Linux x86_64 evaluation produced byte-identical summary and extended
reports as well (SNP F1 0.997591, INDEL F1 0.972460), with runtimes of 416.68 s
for `hkubal/clair3:v2.0.0`, 352.53 s for `hkubal/clair3:v2.0.6`, and 83.37 s for
this branch. Those artifacts are held on the remote validation host and are not
committed here yet.

Both summary files report the metrics for the whole truth set and for the
PASS-filtered subset, so the claim can be checked without re-running the
comparison.
