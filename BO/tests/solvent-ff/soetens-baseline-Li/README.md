LiPF6 1 M in EC:DMC with Soetens (1998) solvents + CL&P ions. Ion charges x0.70 only, no LJ overrides (geometric mixing).
Twin of lpg-baseline-Li; compare f_EC with both and with the fftool-solvent q 0.7 baseline (non-polar/lipf6-0.7,
note that run used the 1 fs / 12 A protocol). Same in.lmp as lpg-baseline-Li except the dump element labels.
Type numbers: P 11, FP 12, Li 13 (as in the LigParGen runs).

 python ~/fftool/fftool 357 dmc_soetens.zmat 450 ec_soetens.zmat 60 pf6.zmat 60 li.zmat --box 48 ; packmol < pack.inp ; (same) --lmp
