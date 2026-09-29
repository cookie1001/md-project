*Individual* optimisations for parallelisation occur per the computer/environment. This, however, focuses on input configurations and what timestep, k-space, H bond constrains, can produce consistent results and save on compute.

Use OTF 0.7 since we have replicates (4)

See if we can cut the production / equilibriated times by seeing how the calculated values change if taking sub-samples of our four replicates - ie can we get away with MSD, coordination from 20ns, can we get away with 5ns equilibriated, etc. Note that Onsager analysis will be ran on final models with long run (50ns +) for proper statistical accuracy.