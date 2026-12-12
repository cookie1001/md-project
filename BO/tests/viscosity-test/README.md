Viscosity test (set up 12 Dec 2026): does the BO pass-2 Green-Kubo recording give a usable viscosity?

r1_p6/NVT = an exact BO pass-2 run (what setup_round.py --stage2 builds): templates/nvt/in.lmp + viscosity.lmp from
BO/lipf6, with data.nvt_start.lmp / pair_diag.lmp / params.inc of the atom-only-BO final r1_p6 (best dynamics:
NVT D Li 0%, PF6 0%, EC -6%, DMC -1% vs expt). 60-box, 20 ns NVT, same start state as finals/r1_p6/NVT, so its D etc.
should match that run within noise; the new part is the viscosity (10 x 2 ns blocks, 500 ps correlation window).

Run (16 ranks, ~8-8.5 h: the same run without viscosity recording took 7.6 h on 16 ranks):
  cd ~/md-project/BO/tests/viscosity-test/r1_p6/NVT && OMP_NUM_THREADS=1 nohup mpirun --use-hwthread-cpus -np 16 --bind-to none ~/lammps/build/lmp -sf omp -pk omp 1 -in in.lmp -log log.lammps > run.out 2>&1 &

Analyse when done (prints D, structure and eta +- SE; writes result_stage2.json and visc_gk_stage2.png):
  cd ~/md-project/BO/tests/viscosity-test/r1_p6/NVT && ~/md-project/.venv/bin/python ~/md-project/BO/lipf6/scripts/analyse_run.py --stage 2 --label r1_p6_visc > analysis_stage2.txt

Check: visc_gk_stage2.png -- the running integral should flatten before the dotted cutoff and the fit should level off at
the same value; expt 4.88 mPa s (uchida2021). Also compare the wall time with finals/r1_p6/NVT/log.lammps (cost of the recording).


# Result:

Too noisy to be included as a stage-2 objective. It wouldn't differentiate between candidates since all would likely have a reasonable viscosity. It does, however, support that our experimental use is reasonable. Stage-3 will include for a highly precise Yeh-Hummer estimate, and final candidates stage-4 will have a precise viscosity. This will be more important for LiOTF where a value of 5 was guessed in past.