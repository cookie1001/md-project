EC:DMC x_EC 0.663, no salt, Soetens (1998) solvent non-bonded terms. Compare density with fftool-EC-0.663 / lpg-EC-0.663
(exp 1.24 g/cm3). Same in.lmp as lpg-EC-0.663 except the dump element labels.

 python ~/fftool/fftool 584 ec_soetens.zmat 297 dmc_soetens.zmat --box 48 ; packmol < pack.inp ; (same) --lmp
