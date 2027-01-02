"""What are the CatWISE 'quasars'? Match them to DESI DR1 quasar targets (2 arcsec) and split by what the spectrum showed.
Then ask which kind changes in number with Galactic dust inside the DESI footprint."""
import importlib.util, json, os
import numpy as np, healpy as hp
from astropy.io import fits
from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("q", os.path.join(H, "25_quasar_dipole.py")); Q = importlib.util.module_from_spec(sp); sp.loader.exec_module(Q); out = {}
D = os.path.join(os.environ.get("DIPOLE_DATA", "/home/user/dipole_data"), "desi"); G = hp.Rotator(coord=["C", "G"])

if __name__ == "__main__":
    c = Q.catwise(); k = (c["w1"] <= 16.4) & (abs(c["b"]) > 30); v = hp.ang2vec(c["l"][k], c["b"][k], lonlat=True); col = c["w12"][k]; p = hp.vec2pix(Q.NS, *v.T)
    t = fits.open(f"{D}/QSO_full_HPmapcut.dat.fits", memmap=True)[1].data; ra, dec, z, loc, typ = (np.array(t[x]) for x in ("RA", "DEC", "Z_not4clus", "LOCATION_ASSIGNED", "SPECTYPE")); typ = np.char.strip(typ.astype(str)); z = np.nan_to_num(np.array(z, float), nan=999.); u = np.asarray(G(hp.ang2vec(ra.astype(float), dec.astype(float), lonlat=True).T)).T
    dist, i = cKDTree(u).query(v, distance_upper_bound=np.radians(2 / 3600)); m = np.isfinite(dist); i = np.where(m, i, 0); obs = m & loc[i].astype(bool); qso = obs & (z[i] > 0) & (z[i] < 20); star = obs & ~qso & (typ[i] == "STAR"); gal = obs & ~qso & (typ[i] == "GALAXY")
    dens = np.bincount(hp.vec2pix(Q.NS, *u.T), minlength=Q.NP); ok = (dens > .7 * np.median(dens[dens > 50])) & ~Q.exclusion() & (abs(Q.B) > 30); s = ok[p]; dust = Q.mean_map(c, c["ebv"]); print(f"{ok.sum()} cells, {s.sum()} CatWISE quasars, chance matches {100*np.median(dens[ok])*np.pi*(2/3600)**2/hp.nside2pixarea(Q.NS, True):.2f}%")
    for a, b in ((.8, .9), (.9, 1.), (1., 1.1), (1.1, 1.2), (1.2, 9), (.8, 9)):
        h = s & (col >= a) & (col < b); o = (h & obs).sum(); r = out[f"{a}-{b}"] = dict(n=int(h.sum()), target=float((h & m).sum() / h.sum()), qso=float((h & qso).sum() / o), star=float((h & star).sum() / o), galaxy=float((h & gal).sum() / o)); print(f"  W1-W2 {a}-{b}: {r['n']:6d}; DESI quasar target {100*r['target']:.0f}%; of those with a spectrum: accepted quasar {100*r['qso']:.1f}%, star {100*r['star']:.2f}%, galaxy {100*r['galaxy']:.1f}%")
    print("change in number per +0.01 in E(B-V), |ecliptic latitude| trend free"); ecl = abs(Q.ELAT)
    P = hp.vec2pix(4, *Q.V[ok].T); U = np.unique(P)
    for nm, h in (("all", col > 0), ("bluer, W1-W2<1.1", col < 1.1), ("  matched to a DESI target", (col < 1.1) & m), ("  no DESI target", (col < 1.1) & ~m), ("redder, W1-W2>1.1", col > 1.1), ("  matched to a DESI target ", (col > 1.1) & m), ("  no DESI target ", (col > 1.1) & ~m)):
        y = np.bincount(p[s & h], minlength=Q.NP)[ok].astype(float); X = np.column_stack([np.ones(len(y)), (dust[ok] - dust[ok].mean()) / .01, (ecl[ok] - ecl[ok].mean()) / 30]); f = lambda g: (lambda q: q[1] / q[0])(np.linalg.lstsq(X[g], y[g], rcond=None)[0]); J = np.array([f(P != x) for x in U]); e = ((J - J.mean()) ** 2).sum() ** .5 * ((len(U) - 1) / len(U)) ** .5; out["dust " + nm.strip()] = [float(f(P > -1)), float(e)]; print(f"  {nm:28s} {100*f(P>-1):+.2f} +- {100*e:.2f} %")
    json.dump(out, open("results/catwise_spectra.json", "w"), indent=1)
