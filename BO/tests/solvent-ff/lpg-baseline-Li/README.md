Control for lpg-transfer-BO: does the LigParGen solvent charge set (carbonyl O: DMC -0.53, EC -0.39)
push Li+ towards DMC on its own, without the x* LJ corrections?
Ion charges x0.70 (to match the fftool-solvent q 0.7 baseline, non-polar/lipf6-0.7).

Same data.lmp, pair.lmp (diagonals only) and in.lmp as lpg-transfer-BO. params.inc keeps only the
ion charge scale (q 0.70); all LJ cross pairs from geometric mixing (no Li-O / Li-F / anion-solvent overrides).

Compare f_EC with lpg-transfer-BO (0.09) and with experiment (0.704).
