# System Environment:

## Packing

60 Salt Molecules, with cube length 45 A; precisely given by:

# created by fftool
tolerance 2.5
filetype xyz
output simbox.xyz

structure dmc_pack.xyz
  number 357
  inside box 1.5000 1.5000 1.5000 46.5000 46.5000 46.5000
end structure

structure ec_pack.xyz
  number 450
  inside box 1.5000 1.5000 1.5000 46.5000 46.5000 46.5000
end structure

structure (anion).xyz
  number 60
  inside box 1.5000 1.5000 1.5000 46.5000 46.5000 46.5000
end structure

structure li_pack.xyz
  number 60
  inside box 1.5000 1.5000 1.5000 46.5000 46.5000 46.5000
end structure


## LAMMPS

timestep 2fs

pppm 1.0e-4 grid

shake on H bonds

long-range cutoff 10.0 A

10ns equilibriation -> average volume from last 5ns for production

50ns production.

Thermo settings are:

fix TPSTAT all npt temp ${TK} ${TK} 200 iso ${PBAR} ${PBAR} 2000

fix TSTAT all nvt temp ${TK} ${TK} 200  


## Analysis
skip first 1ns of prodcution entirely. 

MSD window used is ...

CN method is ...