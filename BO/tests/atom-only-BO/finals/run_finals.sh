#!/bin/bash
# Launch the 60-box confirmation runs (5 ns NPT, ends with data.nvt_start.lmp for a follow-up NVT), in the background.
#   bash run_finals.sh            -> r0_p6 r1_p8 r1_p6 r1_p1, 4 MPI ranks each (16 cores), seed 1
#   NP=4 SEED=2 bash run_finals.sh r1_p8    -> one point, other rank count / seed
# Optional: LMP=/path/to/lmp (default ~/lammps/build/lmp)
# Skips any folder that already has a log.lammps. Output per folder: run.out, log.lammps, dump.lammpstrj, data.eq.lmp, data.nvt_start.lmp.
cd "$(dirname "$0")"
LMP=${LMP:-$HOME/lammps/build/lmp}; NP=${NP:-4}; SEED=${SEED:-1}
RUNS=${*:-"r0_p6 r1_p8 r1_p6 r1_p1"}
for d in $RUNS; do
  if [ -e "$d/log.lammps" ]; then echo "skip $d (log.lammps exists)"; continue; fi
  (cd "$d" && OMP_NUM_THREADS=1 nohup mpirun -np $NP --bind-to none "$LMP" -sf omp -pk omp 1 -in in.lmp -var SEED $SEED > run.out 2>&1 &)
  echo "started $d (np $NP, seed $SEED)"
done
