A change to the objective (including a window on Li -- PF6 pairing, and parameter Li -- F lj radius) was made after r0 and r1 were performed. I.e., these rounds show how there
is a clear tendency to drift to *high* charge scales above 1.0 in order to compensate for under-estimated density. Inlcuding a window on CN for Li -- PF6 should adjust for this,
and the hope is that the conflicting interests can be resolved given enough parameters to find a root underlying fix for the contending issues. 

The final goal is a hope that a highly optimised structure provides good ion dynamics too. If not, a second round BO would be needed beyond the report, and may fix the parameters thus
far but look at ones which perhaps affect dynamics more (epsilon LJ of the same bond types may be considerd.)


The suggestions_r1 and r0 are from the first bo_config (rev1). The new ones are just bo_config.json applied to any r2 and beyond.



# A note:

Round 2 is using a SOPOL rather than GP since we have no data across the Li-F sigma.

Round 4 is undecided yet. waiting on:

 - MSD test on r2_p8
 - An ANION -- SOLVENT LJ term test. 


# Final

r9_m3 is final:

Final parameters: charge scale 0.86, Li–O(EC) 2.147 Å, Li–O(DMC) 2.133 Å, Li–F 2.21 Å, anion–solvent size scale 0.952.
