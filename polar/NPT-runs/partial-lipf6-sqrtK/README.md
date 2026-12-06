Partial (ion-only) Drude LiPF6 WITH epsilon scaling on anion-solvent pairs: eps(PF6-solvent) x sqrt(K_LJ).
Twin of initial-partial-lipf6: identical data-p.lmp (same packing + Drudes), pair-drude.lmp, pair-tt.lmp and
npt-only.lmp (3 ns NPT, 1 fs, seed 12345, average last 2 ns, rescale -> data.nvt_start.lmp). Only pair-sc.lmp differs.

scaling/: how pair-sc.lmp was made
  - fragment.in now includes the solvents (dmc 1:5, ec 6:10, pf6 11:12). The old one listed only pf6, so scaleLJ
    formed no fragment pairs and the old pair-sc.lmp was identical to the unscaled pair.lmp.
  - alpha.ff = polar/baseline-topologies/alpha.ff (OPLS&Pol EC/DMC polarisabilities; the packing copy had ions only).
  - python ../../scripts/scaleLJ.py -f fragment.ff -a alpha.ff -i fragment.in -ip pair.lmp -op pair-sc-fullK.lmp
    K: dmc-dmc 0.97, ec-dmc 0.62, ec-ec 0.46, pf6-dmc 0.49, pf6-ec 0.38 (scaleLJ_report.txt; = OPLS&Pol values).
  - pair-sc.lmp: PF6 (P, FP) x solvent (types 1-10) eps x sqrt(K) [EC 0.614, DMC 0.699]; 20 pairs.
    Solvent-solvent, Li-anything and PF6-PF6 left unscaled (solvent has no Drudes; Li K = 1). Sigma unscaled.
Check: 0-step run on the same configuration, E_vdwl 1483.3 (old pair-sc) -> 1317.5 kcal/mol (new); Coulomb identical;
"Generated 0 of 120 mixed pair_coeff terms" (all pairs explicit).

Run (as before): lmp -in npt-only.lmp   then copy data.nvt_start.lmp to ../../NVT-runs/lipf6-sqrtK/
