# PF6 charge-split test (set up 19 Dec 2026)
**Question:** does a less polar P-F split lower Li-PF6 pairing, so a smaller anion can restore density?
Base point r4_p6: density (1.279, target 1.289) is its only failing term. Per-atom only, no pair corrections.

| run | anion sigma scale | split | P / F charge (before q_scale 0.8244) |
|---|---|---|---|
| ../../lipf6/r4_p6 (reference, done) | 0.9378 | 1.0 (CL&P) | +1.3400 / -0.3900 |
| r4_p6_split0.9 | 0.9378 | 0.9 | +1.1917 / -0.3653 |
| r4_p6_split0.9_sig0.90 | 0.90 | 0.9 | +1.1917 / -0.3653 |

Everything else equals r4_p6: 60-box, 5 ns NPT, seed 1. Split defined in apply_split.py; total anion charge unchanged.
Not part of the BO: do not ingest into lipf6/evals.csv. D from 5 ns is noisy (ions 10-15%), so judge structure and density.
