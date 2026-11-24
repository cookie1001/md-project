#!/bin/bash
#SBATCH --job-name=seed10
#SBATCH --partition=icelake
#SBATCH --nodes=1
#SBATCH --ntasks=6
#SBATCH --cpus-per-task=8
#SBATCH --time=048:00:00
#SBATCH --mem=16G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=a1944734@adelaide.edu.au
#SBATCH --exclusive

set -e

module purge
module use /gpfs/users/a1204390/easybuild_rhel9/modules/all
module load LAMMPS/29Aug2024_update2-foss-2023a-kokkos
module load OpenSSL/1.1nosystem

cd "$SLURM_SUBMIT_DIR"

SEED=10
NTASKS=${SLURM_NTASKS:-6}
CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-8}
export OMP_NUM_THREADS=$CPUS_PER_TASK

echo "SEED=$SEED NTASKS=$NTASKS CPUS_PER_TASK=$CPUS_PER_TASK OMP_NUM_THREADS=$OMP_NUM_THREADS"

# stage 1: minimise + velocities (SEED) + 5 ns NPT -> writes data.nvt_start.lmp
mpirun -np $NTASKS lmp -sf opt -sf omp -pk omp $CPUS_PER_TASK -in in.lmp -var SEED $SEED -log log.npt.lammps

test -s data.nvt_start.lmp || { echo "stage 1 did not write data.nvt_start.lmp"; exit 1; }

# stage 2: 100 ns NVT production from data.nvt_start.lmp
mpirun -np $NTASKS lmp -sf opt -sf omp -pk omp $CPUS_PER_TASK -in in.prod.lmp -log log.prod.lammps