Fully polarisable LiPF6 built AS OPLS&Pol DOES (Wang & Wu; supplementary material), with the CL&Pol scripts.
Same system and protocol as initial-lipf6: 60 LiPF6 + 450 EC + 357 DMC (1:1 v/v, ~1 M), 48 A box, npt-only.lmp
(3 ns NPT, 1 fs, tgnpt/drude, seed 12345, average last 2 ns, rescale -> data.nvt_start.lmp). Only the dump element
labels and one comment differ from initial-lipf6/npt-only.lmp (type order).

What differs from initial-lipf6 (fftool solvents + CL&Pol ion Drudes):
- Solvent charges: RESP q' (SI Table 7). EC: COC +0.9261, OCC -0.6461, OSC -0.4304, C2C +0.1790, HCC +0.0557;
  DMC: COD +1.0706, OCD -0.6592, OSD -0.4672, C4D +0.0635, HCD +0.0660.
- Solvent LJ + bonded: OPLS-AA as in LigParGen (= SI Fig. 2: C=O C 3.55/0.07, OS 2.90/0.14, O 2.96/0.21,
  CT 3.50/0.066, H 2.50/0.03 kcal/mol), from BO/forcefields/ligpargen.
- Li+: LJ sigma 1.506 A, eps 0.165 kcal/mol (SI Fig. 2; was CL&P 2.126/0.018). PF6-: CL&P charges, F sigma 3.118.
- Polarisabilities (SI Table 9): Li 0.019, P 2.460, FP 0.364 (were CL&Pol 0.032/1.237/0.625); EC/DMC as before.
- Unchanged conventions: k = 4184 kJ/mol/A2 in k/2 form = OPLS&Pol K_D 500 kcal (E = K d^2; LAMMPS bond_coeff 500),
  Drude mass 0.4, Thole a 2.6, Tang-Toennies on Li (b 4.5, c 1.0), K_LJ = 1 for Li pairs, no sigma x0.985.

build/: fftool (pack + --lmp --allpairs), polarizer.py -a alpha_oplspol.ff, coul_tt.py -a 13, and
build/scaling/: scaleLJ.py with fragment.in (dmc 1:5, ec 6:10, pf6 11:12). K reproduces SI Table 10:
EC-PF6 0.37 (0.3669), EC-EC 0.46 (0.4518), EC-DMC 0.62 (0.6151), DMC-DMC 0.97 (0.9642), DMC-PF6 0.47 (0.4755).
Check: 5 ps test run stable (no errors, Drude T ~1 K, T_COM ~300 K, all 276 pairs explicit).

Run: lmp -in npt-only.lmp   Compare density with initial-lipf6 (1.205) and full-lipf6-sigma0.985 (1.238); exp 1.289.

Result (3 ns NPT complete, 12.6 h; analysed last 2 ns, step 1000000 on; FINAL-density-window.txt, FINAL-baseline.txt,
FINAL-shell.txt). Density plateaued: 1.248 g/cm3 for both 1 and 2 ns windows (-3.2% vs exp 1.289; initial-lipf6 1.205,
sigma0.985 1.238). Shell: CN EC/DMC/PF6 3.27/0.74/0.006, f_EC 0.82 (exp 0.704); mostly (3,1,0) 0.47 and (4,0,0) 0.40;
SSIP 0.997 (almost no ion pairing). Li-O cutoff ~2.6-2.9 A (small Li sigma 1.506). Indicative D (+YH, 2 ns NPT,
fit 0.5-1 ns): Li -3%, PF6 0%, EC -22%, DMC +31%.
