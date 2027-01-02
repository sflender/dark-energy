"""Number-count dipole of quasars chosen by Gaia alone: the variable AGN of Gaia DR4 (gaiadr4.vari_agn, arXiv:2612.02681), no WISE data.
DIPOLE_DATA/gaia (get_gaia.sh): agn.npy = l, b, G, BP, RP, transits, G observations, redshift, quasar probability, motion and parallax significance; scan.npy = level-8 cell, stars, mean G observations,
mean transits, mean visibility periods of a 10% random subset of DR4 sources with 18<G<20; quasar magnitudes are corrected for SFD dust with one coefficient."""
import importlib.util, json, os
import numpy as np, healpy as hp
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("q", os.path.join(H, "25_quasar_dipole.py")); Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q)
ROOT = os.path.join(Q.R, "gaia"); NP, NS = Q.NP, Q.NS; RG = 2.4; out = {}            # A_G = RG E(B-V)_SFD, usual value for blue sources


def to_gal(m8):
    """level-8 celestial nested map -> NSIDE 64 Galactic ring map."""
    m = hp.ud_grade(m8, NS, order_in="NESTED", order_out="RING"); return hp.get_interp_val(m, *hp.Rotator(coord=["G", "C"])(*hp.pix2ang(NS, np.arange(NP))))


def load():
    d = np.load(f"{ROOT}/agn.npy"); s = np.load(f"{ROOT}/scan.npy"); h = s[:, 0].astype(int); n = np.zeros(hp.nside2npix(256)); o = np.zeros_like(n); n[h] = s[:, 1]; o[h] = s[:, 1] * s[:, 3]
    N = hp.ud_grade(n, NS, order_in="NESTED", order_out="NESTED", power=-2); O = hp.ud_grade(o, NS, order_in="NESTED", order_out="NESTED", power=-2); g = lambda m: hp.get_interp_val(hp.reorder(m, n2r=True), *hp.Rotator(coord=["G", "C"])(*hp.pix2ang(NS, np.arange(NP))))
    return dict(l=d[:, 0], b=d[:, 1], G=d[:, 2], br=d[:, 3] - d[:, 4], nt=d[:, 5], z=d[:, 7]), np.log(np.maximum(g(N), 1)), g(O / np.maximum(N, 1))


def slope(G0, lim, w=.1): k = G0 <= lim; return -2.5 * np.log10(1 - (k & (G0 > lim - w)).sum() / k.sum()) / w


if __name__ == "__main__":
    a, lstar, trans = load(); c = Q.catwise(); ebv = Q.mean_map(c, c["ebv"]); n0 = Q.count(c); base = ~Q.grow(n0 == 0) & (abs(Q.B) > 30) & ~Q.exclusion(); p = hp.ang2pix(NS, a["l"], a["b"], lonlat=True); E = ebv[p]; G0 = a["G"] - RG * E; ecl = abs(Q.ELAT)
    print(f"{len(p)} Gaia-only quasars, {base[p].sum()} in the CatWISE footprint ({100*base.mean():.0f}% of sky); transits per source there: 1,50,99% = {np.percentile(trans[base],[1,50,99]).round(0)}")
    # how well variability finds quasars, from Quaia (not selected by variability): fraction found against number of Gaia visits
    q, _ = Q.quaia("20.5"); u = lambda l, b: hp.ang2vec(l, b, lonlat=True); dist, _ = cKDTree(u(a["l"], a["b"])).query(u(q["l"], q["b"]), distance_upper_bound=np.radians(1 / 3600)); hit = np.isfinite(dist); qp = hp.ang2pix(NS, q["l"], q["b"], lonlat=True); qg = q["phot_g_mean_mag"] - RG * ebv[qp]
    use = base[qp]; t = trans[qp]; ed = np.percentile(trans[base], [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]); mid = np.array([np.median(trans[base][(trans[base] >= x) & (trans[base] <= y)]) for x, y in zip(ed[:-1], ed[1:])]); eff = {}
    for lim in (19., 19.5, 20., 20.3): k = use & (qg < lim); f = np.array([hit[k & (t >= x) & (t <= y)].mean() for x, y in zip(ed[:-1], ed[1:])]); eff[lim] = f; print(f"  G0<{lim}: Quaia quasars found by variability, from least to most visited sky: " + " ".join(f"{100*x:.0f}" for x in f) + " %")
    out["efficiency"] = {str(k): v.tolist() for k, v in eff.items()}; out["transits"] = mid.tolist()
    al = .7                                                                       # optical spectral index of quasars (S ~ nu^-alpha)
    for lim in (19., 19.5, 20., 20.3):
        k = G0 <= lim; n = np.bincount(p[k], minlength=NP).astype(float); x = slope(G0[k & base[p]], lim); D = (2 + x * (1 + al)) * Q.BETA; e = np.interp(trans, mid, eff[lim]); T = np.log(trans); print(f"\n== G0<{lim}: slope {x:.2f}, expected {1e3*D:.1f}")
        for tag, kw in (("no correction", {}), ("visit efficiency from Quaia", dict(mult=e)), ("free visits trend", dict(temp=[T, T ** 2])), ("free visits + ecliptic", dict(temp=[T, T ** 2, ecl])), ("free visits + ecliptic + dust", dict(temp=[T, T ** 2, ecl, ebv])), ("... + stars", dict(temp=[T, T ** 2, ecl, ebv, lstar]))): Q.report(f"{lim} {tag}", n, base, D, out, **kw)
        kw = dict(temp=[T, T ** 2, ecl, ebv]); cut = np.median(ebv[base])
        for tag, ok in (("|b|>40", base & (abs(Q.B) > 40)), ("|b|>50", base & (abs(Q.B) > 50)), ("cleaner half", base & (ebv < cut)), ("dustier half", base & (ebv >= cut))): Q.report(f"{lim} full fit, {tag}", n, ok, D, out, **kw)
    json.dump(out, open("results/gaia_quasars.json", "w"), indent=1)
