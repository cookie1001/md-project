#!/bin/bash
#SBATCH --job-name=pf6-oplspol-sigma0.985
#SBATCH --partition=icelake
#SBATCH --nodes=1
#SBATCH --ntasks=6
#SBATCH --cpus-per-task=8
#SBATCH --time=012:00:00
#SBATCH --mem=32G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=a1944734@adelaide.edu.au
#SBATCH --exclusive

module purge
module use /gpfs/users/a1204390/easybuild_rhel9/modules/all
module load LAMMPS/29Aug2024_update2-foss-2023a-kokkos
module load OpenSSL/1.1nosystem

cd "$SLURM_SUBMIT_DIR"

NTASKS=${SLURM_NTASKS:-6}
CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-8}

export OMP_NUM_THREADS=$CPUS_PER_TASK

echo "Using NTASKS=$NTASKS CPUS_PER_TASK=$CPUS_PER_TASK OMP_NUM_THREADS=$OMP_NUM_THREADS"

mpirun -np $NTASKS lmp -sf opt -sf omp -pk omp $CPUS_PER_TASK -in npt-only.lmp