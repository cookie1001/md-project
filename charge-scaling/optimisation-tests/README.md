*Individual* optimisations for parallelisation occur per the computer/environment. This, however, focuses on input configurations and what timestep, k-space, H bond constrains, can produce consistent results and save on compute.

Use OTF 0.7 since we have replicates (4)

See if we can cut the production / equilibriated times by seeing how the calculated values change if taking sub-samples of our four replicates - ie can we get away with MSD, coordination from 20ns, can we get away with 5ns equilibriated, etc. Note that Onsager analysis will be ran on final models with long run (50ns +) for proper statistical accuracy.


## A note:

- All ran for OTF 0.7-charge scaled, constant input data file with velocity set-seed 12345. The only differences are in pppm tolerance and timestep. Baseline is pppm 1.0e-5, SHAKE on H bonds (may be worthwhile checking if no-shake gives better productions for final analyses), and timestep 1fs. Folder names reflect deviations from this baseline.



## Current Plans:

- Do one run (OTF 0.7) at 4th order pppm, 2fs timestep, SHAKE on, removed hybrid (which was never needed for nonpolar case), on my personal computer. If it comes back consistent with the 4 seeded runs we have (OTF 0.7 at 1fs, SHAKE on, hybrid set up, 5th order pppm, and on HPC build lammps) then we can safely conclude that runs of this cheaper kind are plausible. This run is 'full-optimised' one.

Further tests: INTEL vs GCC optimised LAMMPS builds - beyond that, there is *much* more, but it is not worth investing more into it beyond doing the obvious optimisations in the maths that boosts performance via simple lmp builds or input settings.