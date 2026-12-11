Anion-scale test (11 Dec 2026): does scaling P sigma along with F sigma change anything?
Same as ../../atom-only-BO/finals/r1_p6 (60-box, 5 ns NPT, seed 1, identical in.lmp/data.lmp/pair_diag.lmp) except
params.inc has one extra line: P sigma 3.74 -> 3.2365 A (x 0.865385, the same factor as F 3.12 -> 2.70), P eps unchanged.
Purpose: decide whether the final BO's whole-anion sigma scale differs in practice from an F-only scale for PF6.
Compare: analyse_run.py result.json (theta, density, CNs, f_EC, contacts) and quick NPT self-D against finals/r1_p6.
Reference noise (60-box 5 ns NPT, x* 3 seeds): density SD 0.0001, f_EC SD 0.013; ion D from NPT ~10%.
Run: OMP_NUM_THREADS=1 nohup mpirun -np 16 --bind-to none ~/lammps/build/lmp -sf omp -pk omp 1 -in in.lmp -var SEED 1 > run.out 2>&1 &
