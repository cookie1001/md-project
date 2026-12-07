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

STOPPED EARLY (killed by hand, 7 Dec 2026) at ~0.235 ns of the planned 3 ns NPT: the density had plateaued and the
model is not being pursued (see BO/PLAN.md, "Open issue: solvent parameters in the polarisable models").
No data.eq.lmp / data.nvt_start.lmp were written; the log stops at 0.228 ns (buffered), the dump at 0.235 ns (last
frame complete).

Quick analysis (0.10-0.235 ns, indicative only: Li+ shells exchange on ns timescales):
- Density 1.238 +/- 0.002 g/cm3 (-3.9% vs 1.289); original full model 1.206 (-6.5%) over the same window, and its
  3 ns value (1.205) shows this short window is representative for density.
- quick-run.txt (baseline.py from step 100000): CN EC 2.93, DMC 1.31, PF6 0.65, total 4.90, f_EC 0.691
  (original full model: CN EC 3.64, DMC 1.12, PF6 0.38, f_EC 0.765).
Conclusion: sigma x0.985 recovers ~2.6% of density and changes the shell, but the model stays ~4% too dilute. The
OPLS&Pol build as published (../full-lipf6-oplspol) is similarly ~4% low, so the deficit looks like a property of this
model class in the EC-rich electrolyte rather than of this build (see BO/PLAN.md, corrected 7 Dec 2026).
