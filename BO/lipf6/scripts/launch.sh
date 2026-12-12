#!/bin/bash
# Launch LAMMPS in the background in each given folder (relative to BO/lipf6), NP MPI ranks each.
#   NP=4 bash scripts/launch.sh in.lmp r3_p1 r3_p2 ...          pass 1 (in each point folder) or pass 2 (point/NVT)
#   NP=8 bash scripts/launch.sh in_ext.lmp r2_p4/NVT            pass 3 (continues pass 2 to 100 ns)
# Output per folder: run.out + log.lammps (in.lmp) or run_ext.out + log_ext.lammps (in_ext.lmp). A folder that already
# has that log is skipped. setsid + nohup: runs survive closing the terminal/app. Seed: SEED env (default 1). LMP env overrides the binary (default ~/lammps/build/lmp).
# This PC (16 cores / 32 threads): 4 x 8 ranks gave the best total throughput for 60-box runs (--use-hwthread-cpus).
cd "$(dirname "$0")/.."
IN=$1; shift
[ -z "$IN" ] || [ $# -eq 0 ] && { echo "usage: NP=4 bash scripts/launch.sh in.lmp|in_ext.lmp <folder> ..."; exit 1; }
LMP=${LMP:-$HOME/lammps/build/lmp}; NP=${NP:-4}; SEED=${SEED:-1}
tag=""; [ "$IN" = "in_ext.lmp" ] && tag="_ext"
for d in "$@"; do
  [ -f "$d/$IN" ] || { echo "skip $d: no $IN"; continue; }
  [ -e "$d/log$tag.lammps" ] && { echo "skip $d: log$tag.lammps exists"; continue; }
  (cd "$d" && OMP_NUM_THREADS=1 setsid nohup mpirun --use-hwthread-cpus -np $NP --bind-to none "$LMP" -sf omp -pk omp 1 \
      -in "$IN" -log "log$tag.lammps" -var SEED $SEED > "run$tag.out" 2>&1 < /dev/null &)
  echo "started $d ($IN, np $NP, seed $SEED)"
done
