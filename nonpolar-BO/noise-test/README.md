quick noise test on the settings we propose for a quick-scan BO algorithm - equilibriation NPT only at 5ns, analysing just structure. 

The noise from these replicates should infer BO objective tolerances. If too large, a longer equilibriation is required.

The runs are at the standard optimised environment, and take just 0.7 charge scaled LiPF6 in EC:DMC. Methodology is a different packmol and velocity seed per run to avoid bias in starting structure, which is more likely to occur in a breif 3-5ns run on structural properties (ie the initial conditions matter for a structural analysis of 5ns where strong structures could hold the entire lenght).


*Test whether 3ns would also suffice, or if 5ns seems needed (run analysis on both)*

*compare the CN calculated from NPT to the typical NPT from production*

Beyond the report, dynamical properties can be included, but as revealed, this would take longer. It may be more suitable to just take some manual tuning on the quick-scan.