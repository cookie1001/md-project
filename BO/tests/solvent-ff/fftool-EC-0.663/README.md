fftool x_EC = 0.7 

 ~/fftool/fftool 584 ec.zmat 297 dmc.zmat --box 48 --lmp
density 13.23 mol/L  box [48.0 48.0 48.0] A
molecule_file      species           nmol force_field      natom nbond source  charge
  ec.zmat          ec                 584 ec.ff               10    10 file   +0.0000
  dmc.zmat         dmc                297 dmc.ff              12    11 file   +0.0000
LAMMPS files units real
  in.lmp
  data.lmp