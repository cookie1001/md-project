Neat DMC with the OPLS&Pol build (same files as full-lipf6-oplspol/build): replication check of the published
OPLS&Pol neat-DMC density, SI Table 12: 1.0670 g/cm3 at 298.15 K (exp ~1.07).
If this reproduces ~1.067, the build is faithful and the -4% in full-lipf6-oplspol is the model's behaviour in an
EC-rich 1 M LiPF6 system (OPLS&Pol only validated LiPF6:EC:DMC 1:3:7 on solvation/speciation, not density).

System: 750 DMC, 48 A box (as fftool-DMC / lpg-DMC / soetens-DMC), RESP charges, LigParGen OPLS-AA LJ, OPLS&Pol alpha,
k 4184 (k/2 form), Thole 2.6. K_LJ dmc-dmc 0.968 (SI Table 10: 0.9642), no sigma scaling. No Li -> no Tang-Toennies.
npt-only.lmp = full-lipf6-oplspol/npt-only.lmp minus coul/tt, with DMC-only groups / fix drude / dump labels
(3 ns NPT, 1 fs, tgnpt/drude, seed 12345). 1 ps test: stable, Drude T ~1 K, all 36 pairs explicit.
build/: fftool + packmol, polarizer.py -a alpha_oplspol.ff, scaling/ (scaleLJ.py, fragment.in dmc 1:5).

Run: lmp -in npt-only.lmp   (density plateaus within ~0.1-0.2 ns in these Drude runs; ~1 ns is enough to judge)
