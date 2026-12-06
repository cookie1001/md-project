Fully polarisable LiPF6 (Drude on ions, EC and DMC) with the CL&Pol ad-hoc sigma correction: sigma x 0.985.
Twin of initial-lipf6 (which gave density -6.5%): identical data-p.lmp, pair-drude.lmp (Thole), pair-tt.lmp
(Tang-Toennies on Li) and npt-only.lmp (3 ns NPT, 1 fs, seed 12345, average last 2 ns, rescale -> data.nvt_start.lmp).
Only pair-sc.lmp differs.

scaling/: python ../../scripts/scaleLJ.py -f fragment.ff -a alpha.ff -i fragment.in -ip pair.lmp -op pair-sc.lmp -s
  - Same inputs as the original full model: without -s these reproduce initial-lipf6/pair-sc.lmp exactly (91/91 pairs).
  - eps: unchanged vs initial-lipf6 (K: dmc-dmc 0.97, ec-dmc 0.62, ec-ec 0.46, pf6-dmc 0.49, pf6-ec 0.38).
  - sigma x 0.985 on all 78 pairs between fragment atoms (EC, DMC, PF6, incl. PF6-PF6); 13 Li pairs unscaled.
Check: 0-step run on the same configuration, E_vdwl 762.5 (old) -> -312.0 kcal/mol (new); Coulomb identical;
"Generated 0 of 276 mixed pair_coeff terms".

Run: lmp -in npt-only.lmp   (compare density with initial-lipf6: 1.205 g/cm3, exp 1.289)
