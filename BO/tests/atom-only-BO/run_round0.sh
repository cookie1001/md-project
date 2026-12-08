#!/bin/bash
# Launch round-0 runs (20-box, 10 ns NPT), 2 MPI ranks each, in the background.
#   this PC (16 cores):  bash run_round0.sh here    -> rep_s1-s3 + r0_p1..p5  (8 x 2 cores)
#   other PC:            bash run_round0.sh other   -> r0_p6..p8              (3 x 2 cores)
# Optional: LMP=/path/to/lmp bash run_round0.sh other   (default ~/lammps/build/lmp)
# Skips any folder that already has a log.lammps. Output per folder: run.out, log.lammps, dump.lammpstrj, data.eq.lmp.
cd "$(dirname "$0")"
LMP=${LMP:-$HOME/lammps/build/lmp}
case "$1" in
  here)  RUNS="rep_s1:1 rep_s2:2 rep_s3:3 r0_p1:1 r0_p2:1 r0_p3:1 r0_p4:1 r0_p5:1" ;;
  other) RUNS="r0_p6:1 r0_p7:1 r0_p8:1" ;;
  *) echo "usage: bash run_round0.sh here|other"; exit 1 ;;
esac
for item in $RUNS; do
  d=${item%%:*}; seed=${item##*:}
  if [ -e "$d/log.lammps" ]; then echo "skip $d (log.lammps exists)"; continue; fi
  (cd "$d" && OMP_NUM_THREADS=1 nohup mpirun -np 2 --bind-to none "$LMP" -sf omp -pk omp 1 -in in.lmp -var SEED $seed > run.out 2>&1 &)
  echo "started $d (seed $seed)"
done
