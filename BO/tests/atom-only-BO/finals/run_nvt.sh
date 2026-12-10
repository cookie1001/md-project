#!/bin/bash
# Launch the 20 ns NVT runs (60-box, from each final's data.nvt_start.lmp) in the background. Run folder: <point>/NVT
#   bash run_nvt.sh                     -> all 4 at once, 8 ranks each (all 32 threads)
#   NP=10 bash run_nvt.sh r0_p6 r1_p8 r1_p1   -> chosen points, other rank count
# Optional: LMP=/path/to/lmp (default ~/lammps/build/lmp)
# Skips any folder that already has a log.lammps. Progress: tail -n 2 */NVT/run.out   (10,000,000 steps = 20 ns)
cd "$(dirname "$0")"
LMP=${LMP:-$HOME/lammps/build/lmp}; NP=${NP:-8}
RUNS=${*:-"r0_p6 r1_p8 r1_p6 r1_p1"}
for d in $RUNS; do
  if [ -e "$d/NVT/log.lammps" ]; then echo "skip $d/NVT (log.lammps exists)"; continue; fi
  (cd "$d/NVT" && OMP_NUM_THREADS=1 nohup mpirun --use-hwthread-cpus -np $NP --bind-to none "$LMP" -sf omp -pk omp 1 -in in.lmp > run.out 2>&1 &)
  echo "started $d/NVT (np $NP)"
done
