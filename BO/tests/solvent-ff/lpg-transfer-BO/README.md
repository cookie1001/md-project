Transfer the old x* from initial PF6 BO and see how it performs structurally with solvents defined by ligpargen rather than the fftool opls database.

 ~/fftool/fftool 357 dmc_lpg.zmat 450 ec_lpg.zmat 60 pf6.zmat 60 li.zmat --box 48 --lmp
density 13.92 mol/L  box [48.0 48.0 48.0] A
molecule_file      species           nmol force_field      natom nbond source  charge
  dmc_lpg.zmat     dmc_lpg            357 dmc_lpg.ff          12    11 file   +0.0000
  ec_lpg.zmat      ec_lpg             450 ec_lpg.ff           10    10 file   +0.0000
  warning: PF6- angle F-P-F 2-1-7 180.00 removed
  warning: PF6- angle F-P-F 3-1-6 180.00 removed
  warning: PF6- angle F-P-F 4-1-5 180.00 removed
  pf6.zmat         PF6-                60 pf6.ff               7     6 file   -1.0000
  li.zmat          Li+                 60 li.ff                1     0 file   +1.0000
LAMMPS files units real
  in.lmp
  data.lmp



  python ~/md-project/nonpolar-BO/scripts/render_params.py --config ~/md-project/nonpolar-BO/pf6/bo/bo_config.json --salt pf6 \
    --data data.lmp --in-lmp pair.lmp \
    --q-scale 0.86 --sigma-li-oec 2.147 --sigma-li-odmc 2.133 \
    --sigma-li-fp 2.21 --sigma-an-solv-scale 0.952