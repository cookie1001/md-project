#!/bin/bash
#SBATCH --job-name=MD-scaled-0.7
#SBATCH --partition=icelake
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=8
#SBATCH --time=024:00:00
#SBATCH --mem=4G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=a1944734@adelaide.edu.au
#SBATCH --exclusive

module purge
module use /gpfs/users/a1204390/easybuild_rhel9/modules/all
module load LAMMPS/29Aug2024_update2-foss-2023a-kokkos
module load OpenSSL/1.1nosystem

cd "$SLURM_SUBMIT_DIR"

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

mpirun -np $SLURM_NTASKS lmp -sf omp -pk omp $SLURM_CPUS_PER_TASK -in in.lmp
