# Ion charges x0.70 only (matches the fftool-solvent q 0.7 baseline, non-polar/lipf6-0.7).
# No LJ overrides: every cross pair (incl. Li-O, Li-F, F-solvent) from geometric mixing of pair.lmp diagonals.
set type 13 charge 0.70000000   # Li  (data.lmp 1.000000)
set type 11 charge 0.93800000   # P  (data.lmp 1.340000)
set type 12 charge -0.27300000   # FP  (data.lmp -0.390000)
