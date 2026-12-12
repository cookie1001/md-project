#!/usr/bin/env python3
"""
contacts.py -- Li+ contact distances from a fine Li-X g(r). MAIN value (12 Dec 2026): gauss_A, the centre of a Gaussian
fitted to the first-shell distance distribution n(r) ~ r^2 g(r) up to the shell cutoff (width gauss_l_A). That is what
the neutron papers report (Kameda 2007/2016, Maeda 2017 fit exp(-l^2 Q^2/2) sin(Qr)/(Qr): a Gaussian spread of Li-X
distances, centre r, rms width l ~0.07-0.10 A, holding the whole first shell), so compare it with them; the BO scores it.
Also given: first g(r) peak (quadratic fit round the maximum; ~0.01-0.04 A below the Gaussian) and the mean Li-X
distance inside the cutoff (pulled up by the shell's tail). Used by analyse.py, shell_analysis.py and the BO
analyse_run.py (analysis-scripts/contacts.py and BO/lipf6/scripts/contacts.py are identical).

    from contacts import contact_distances
    rows = contact_distances(u, cations, {"EC": ec_O, "DMC": dmc_O, "ANION": anion_F, "ANION centre": anion_P},
                             cutoffs={"EC": 2.55, ...})       # cutoff per group; groups without one use 3.0 A

Peak: g(r) over 1.0-4.5 A in 0.01 A bins, on at most --max-frames frames spread over the trajectory; the maximum
below the cutoff is refined with a quadratic through +-3 bins. Mean: average Li-X distance over all Li-X pairs inside
the cutoff (nearest X per Li per molecule is NOT applied: every atom of the group within the cutoff counts).
n_pairs = mean number of Li-X pairs inside the cutoff per frame; a peak from very few pairs is noisy.
Literature (Li-O, Li-F): neutron Li-O(EC) 1.90, Li-O(PC) 2.04, Li-O(DMC) 2.08, Li-F(PF6) 2.03 +- 0.06 A;
AIMD Li-O ~1.9 A (Ong et al., J. Phys. Chem. B 2015, 119, 1535).
"""
import numpy as np
from scipy.optimize import curve_fit
from MDAnalysis.analysis.rdf import InterRDF
from MDAnalysis.lib.distances import distance_array

R_LO, R_HI, NBINS = 1.0, 4.5, 350


def contact_distances(u, li, groups, cutoffs=None, max_frames=500, default_cut=3.0):
    cutoffs = cutoffs or {}
    n = len(u.trajectory); step = max(1, n // max_frames)
    out = {}
    for name, g in groups.items():
        if len(g) == 0:
            continue
        cut = float(cutoffs.get(name, default_cut))
        r = InterRDF(li, g, nbins=NBINS, range=(R_LO, R_HI)).run(step=step)
        x, y = r.results.bins, r.results.rdf
        m = x < cut
        if not m.any() or y[m].max() <= 0:
            out[name] = {"peak_A": float("nan"), "g_peak": 0.0, "mean_A": float("nan"), "n_pairs": 0.0, "cutoff_A": cut,
                         "gauss_A": float("nan"), "gauss_l_A": float("nan")}
            continue
        j = int(np.argmax(np.where(m, y, -1)))
        lo, hi = max(0, j - 3), min(len(x), j + 4)
        A, B, _ = np.polyfit(x[lo:hi], y[lo:hi], 2)
        peak = float(-B / (2 * A)) if A < 0 and x[lo] <= -B / (2 * A) <= x[hi - 1] else float(x[j])
        gc, gl = gauss_centre(x[m], y[m], peak)
        dsum, dn, nf = 0.0, 0, 0
        for ts in u.trajectory[::step]:
            d = distance_array(li.positions, g.positions, box=ts.dimensions)
            inside = d[d < cut]
            dsum += inside.sum(); dn += inside.size; nf += 1
        out[name] = {"peak_A": peak, "g_peak": float(y[j]), "mean_A": float(dsum / dn) if dn else float("nan"),
                     "n_pairs": dn / nf / len(li), "cutoff_A": cut, "gauss_A": gc, "gauss_l_A": gl}
    return out


def gauss_centre(x, g, peak):
    """Centre and rms width of a Gaussian fitted (least squares) to n(r) = r^2 g(r) over the first shell (r < cutoff)."""
    n = x ** 2 * g
    f = lambda r, a, c, l: a * np.exp(-(r - c) ** 2 / (2 * l ** 2))
    try:
        (a, c, l), _ = curve_fit(f, x, n, p0=[n.max(), peak, 0.1])
    except (RuntimeError, ValueError):
        return float("nan"), float("nan")
    return (float(c), float(abs(l))) if x[0] < c < x[-1] else (float("nan"), float("nan"))


def print_contacts(c, title="Li+ contact distances"):
    print(f"\n=== {title} (gauss = Gaussian centre of the first shell, as neutron fits; [g(r) peak, mean inside cutoff]) ===")
    for k, v in c.items():
        print(f"  Li-{k:<13s} gauss {v.get('gauss_A', float('nan')):.3f} A (l {v.get('gauss_l_A', float('nan')):.3f})   "
              f"[peak {v['peak_A']:.3f} A (g {v['g_peak']:.1f})   mean {v['mean_A']:.3f} A]   "
              f"cutoff {v['cutoff_A']:.2f} A   pairs/Li {v['n_pairs']:.2f}")
    print("  (exp: Li-O(EC) 1.90, Li-O(DMC) 2.08, Li-F(PF6) 2.03 A; AIMD Li-O ~1.9 A)")
