# Exemplar analysis: LiPF6 final model, HPC replicate seed 2

Full analysis of one representative production run, to show every check behind the numbers in `results.xlsx`.

**System:** LiPF6 in EC/DMC, final BO parameters (r9_m3: q 0.86, σ Li–O(EC) 2.147 Å, σ Li–O(DMC) 2.133 Å, σ Li–F 2.21 Å, anion–solvent scale 0.952). 60 ion pairs + 450 EC + 357 DMC (9264 atoms).
**Run:** NPT 5 ns (`nonpolar-BO/pf6/bo/r9_m3_s2`), then NVT 100 ns at 298.15 K, 2 fs, dumped every 5 ps (`nonpolar-BO/pf6/finals/HPC/NVT-seed2`).
**Analysis settings:** first 1 ns of NVT discarded; data file with the scaled charges (`data.nvt_start.lmp`); MSD fit from 1 ns lag to 0.4 × analysed length (1–39.6 ns); solvation cutoffs = first g(r) trough.

| Folder | Script(s) | What it shows | Key result |
|---|---|---|---|
| `01-structure` | `baseline.py` | density, Li⁺ shell, RDFs + trough plots, contact-atom vs whole-molecule | ρ 1.2887 g/cm³ (−0.02%); CN EC/DMC/PF6 2.70/1.12/0.20; f_EC 0.707 (exp 0.704) |
| `02-diffusion` | `baseline.py`, `msd_bootstrap.py`, `msd_loglog.py`, `msd_endscan.py`, `msd_block.py` | MSD, D with bootstrap errors, diffusive-regime check, fit-end sensitivity, block averages | D +YH vs exp: Li⁺ −14%, PF6⁻ −24%, EC −15%, DMC −16%; log-log slope 0.98–1.02 |
| `03-convergence` | `cn_blocks.py` | coordination numbers in 5 ns blocks from the start of NVT | flat from the first block (changes ≤ 0.005) |
| `04-thermo` | `thermo_blockavg.py`, `plot_thermo.py`, `density_window.py` | NVT temperature/pressure/energy stability; NPT density convergence | T 298.13 K steady; NPT density converged to < 0.1% |
| `05-onsager` | `onsager.py` (fit 1–5 ns) | conductivity, ionicity, transference, Onsager coefficients | σ 5.76 mS/cm, ionicity 0.71, t⁺ 0.45, ρ⁺ 0.49 (single run; 5-replicate result in `results.xlsx`) |
| `06-shell` | `shell_analysis.py` | shell compositions, pairing classes, residence times | 80% SSIP / 19% CIP / 0.6% AGG; τ EC 885, DMC 645, PF6⁻ 235 ps |

**Notes**
- Baseline structure was computed at 20 ps frame spacing (memory limit of the solvation analysis); all MSD-based results use the full 5 ps.
- `msd_endscan`: D for PF6⁻, EC and DMC changes ≤ 5% for fit ends from 0.2 to 0.8 of the run; Li⁺ drifts down ~11% over that range, with 0.4 near the middle.
- `thermo_blockavg` flags NVT pressure as "not plateaued": this is an artefact of a near-zero mean (−5 atm, s.d. 448 atm); the trend is not significant.
- `msd_block`: five ~20 ns blocks agree with the full-run D within 1–4%; their 95% intervals (3–5%) match the bootstrap errors.
