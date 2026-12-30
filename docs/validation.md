# Validation record

Linux, Python 3.10, PyTorch 2.6.0 with CUDA 12.4. The online backend fetch passed both file checks. Training was tested with verified local files. Five unit tests cover panel overlap, field isolation, block balance, label transfer with persistence, and invalid inputs. The synthetic notebook ran end to end with a local backend.

## Distribution checks

Windows, Python 3.12, PyTorch 2.6.0 on CPU. Ten unit cases passed, including continuous transfer with missing or reordered references. The wheel installed in an isolated environment and passed the dependency check. Both upstream file checks, the three-step demo and the code cells of the synthetic notebook ran successfully.

For a separate file-based check, we used 200 synthetic observations per side in two fields. We fitted three steps, saved both AnnData objects and reopened them. Direct and joint predictions for one continuous score and two withheld columns agreed with averages computed independently from the full Euclidean distance matrix. These tests check implementation and file handling. They do not measure biological performance.

## ICON2 native panels, seed 29

CosMx: 4,272 cells and 846 private genes. Xenium: 5,000 cells and 185 private genes. Shared: 154 genes. The 300-step run produced 9,446 anchors. Both directions used the same fit and 15-neighbor transfer. The four macro-F1 scores matched archived values for this seed.

| Reference to query | Direct | Joint PCA |
|---|---:|---:|
| CosMx to Xenium | 0.577095 | 0.776234 |
| Xenium to CosMx | 0.550458 | 0.733114 |

These are single-run regression checks from the original Linux evaluation. They do not measure between-donor uncertainty or establish superiority over other methods. The real matrices are not distributed. The automated tests use synthetic data only.
