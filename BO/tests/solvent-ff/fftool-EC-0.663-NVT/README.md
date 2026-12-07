20 ns NVT of the salt-free fftool/OPLS solvent, continuing from ../fftool-EC-0.663/data.nvt_start.lmp (end of the 5 ns NPT,
box rescaled to the mean volume, velocities kept). Same NVT settings as the BO finals (2 fs, SHAKE X-H, 10 A, PPPM 1e-4,
Nose-Hoover 298.15 K, dump every 5 ps). Purpose: a proper NVT value for neat-solvent D, to firm up the NPT estimate
(fftool solvent vs Uchida SI: neat DMC -34%, x_EC 0.663 EC -19% / DMC -21%; see ../solvent-ff-results.xlsx).
Run: lmp -in in.lmp   (then: solvent_msd.py, skip 1 ns, fit 1 ns - 0.4 x run, YH with Uchida eta)
