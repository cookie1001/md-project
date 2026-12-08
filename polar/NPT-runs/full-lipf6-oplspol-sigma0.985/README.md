OPLS&Pol full Drude LiPF6 with the CL&Pol ad-hoc sigma correction (sigma x 0.985), as suggested by supervisor (7 Dec).
Twin of ../full-lipf6-oplspol (density 1.248, -3.2%): identical data-p.lmp, pair-drude.lmp, pair-tt.lmp and
npt-only.lmp (3 ns NPT, 1 fs, seed 12345, average last 2 ns, rescale -> data.nvt_start.lmp). Only pair-sc.lmp differs.

scaling/: python ../../../scripts/scaleLJ.py -f fragment.ff -a alpha_oplspol.ff -i fragment.in -ip pair.lmp -op pair-sc.lmp -s
  - Inputs copied from ../full-lipf6-oplspol/build/scaling; without -s they reproduce its pair-sc.lmp exactly.
  - eps unchanged (K as SI Table 10: dmc-dmc 0.97, ec-dmc 0.62, ec-ec 0.46, pf6-dmc 0.47, pf6-ec 0.37).
  - sigma x 0.985 on all 78 pairs between fragment atoms (EC, DMC, PF6, incl. PF6-PF6); 13 Li pairs unscaled
    (same treatment as ../full-lipf6-sigma0.985).
Checks (8 Dec): 0-step on the same configuration, E_vdwl -919.2 -> -1681.1 kcal/mol, Coulomb identical,
"Generated 0 of 276 mixed pair_coeff terms"; 2 ps test stable (no errors, Drude T ~1 K, T_COM ~298 K).

Run: lmp -in npt-only.lmp   (density plateaus in ~0.2 ns; compare with 1.248 unscaled, exp 1.289; production only if
within ~2%)
