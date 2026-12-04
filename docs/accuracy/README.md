# Accuracy evidence

These files are the `hap.py` output that backs the accuracy claims in
[the accuracy evaluation](../accuracy_evaluation.md) and in the manuscript
(`docs/bioinformatics_submission.md`, Section 3.6 and Table 9).

## Calling accuracy against GIAB v5.0q

| Directory | Contents |
| --- | --- |
| `macos/` | Original Python versus this branch on native macOS ARM64. Summary and extended reports are **byte-identical** (summary MD5 `456185eb26460eec0122e3ccb029b26f`). SNP F1 0.997479, INDEL F1 0.972492. |
| `linux-x86_64/` | `hkubal/clair3:v2.0.0` versus this branch on native Linux x86_64. Summary and extended reports are **byte-identical**. SNP F1 0.997591, INDEL F1 0.972460. `happy-original-latest.summary.csv` is the same evaluation for `hkubal/clair3:v2.0.6`, and it is **identical to this branch's summary** as well. |

Runtimes for those x86_64 runs: 416.68 s for v2.0.0, 352.53 s for v2.0.6, and
83.37 s for this branch.

## Trained-checkpoint accuracy on an independent region

`trained-checkpoints/` holds the same evaluation for checkpoints fine-tuned by each
implementation on chr21:13-14 Mb and then used to call chr20 with the same caller.
The reports are **not** identical, because training is stochastic, but the metrics
agree to within 0.00003 on SNP F1 and 0.00014 on INDEL F1:

| Checkpoint | SNP F1 | INDEL F1 | SNP F1 (PASS) | INDEL F1 (PASS) |
| --- | ---: | ---: | ---: | ---: |
| Original-trained | 0.997163 | 0.960825 | 0.997189 | 0.960570 |
| Rust-trained | 0.997189 | 0.960960 | 0.997228 | 0.960328 |

Both fine-tuned models score slightly below the pretrained model on chr20
(SNP F1 0.997591, INDEL F1 0.972460), and they do so to the same extent. That is a
property of the one-epoch fine-tuning protocol on a small region, not a difference
between the implementations.
