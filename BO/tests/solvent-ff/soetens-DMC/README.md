Pure DMC with Soetens, Millot & Maigret (1998) solvent non-bonded terms (BO/forcefields/soetens). Compare density with
fftool-DMC / lpg-DMC (exp 1.07 g/cm3). Same in.lmp as lpg-DMC except the dump element labels (type order differs).

 python ~/fftool/fftool 750 dmc_soetens.zmat --box 48 ; packmol < pack.inp ; python ~/fftool/fftool 750 dmc_soetens.zmat --box 48 --lmp
