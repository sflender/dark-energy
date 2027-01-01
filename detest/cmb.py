"""Full CMB: Planck 2018 plik-lite TTTEEE (l>=30), two Gaussian low-l TT bins,
a Gaussian tau prior standing in for low-l EE, and ACT DR6 + Planck PR4 lensing.
Spectra from CAMB with PPF dark energy so w may cross -1."""
import io, os, sys, contextlib, warnings
import numpy as np
import camb
from .background import MNU

PL = os.environ.get("PLANCK_LITE", "/home/user/heatherprince/planck-lite-py")
ACT = os.environ["ACT_LENS"]
TAU = (0.0544, 0.0073)          # Planck 2018 lowE
NAMES = ["h", "obh2", "och2", "tau", "logA", "ns", "Acal", "w0", "wa"]
X0 = np.array([.681, .02245, .1185, .057, 3.047, .968, 1.0, -.85, -.6])
STEP = np.array([.004, .00015, .001, .006, .012, .004, .002, .05, .2])
LMAX = 3000


class CMB:
    def __init__(self, lensing=True):
        sys.path.insert(0, PL)
        from planck_lite_py import PlanckLitePy
        p = PlanckLitePy(data_directory=PL + "/data", year=2018, spectra="TTTEEE", use_low_ell_bins=True)
        nt, ne = p.nbintt, p.nbinte

        def binmat(lmin, lmax, off, w):
            M = np.zeros((len(lmin), LMAX + 1))
            for i, (a, b) in enumerate(zip(lmin, lmax)):
                M[i, a + off:b + off + 1] = w[a:b + 1]
            return M
        self.Bt = binmat(p.blmin_TT[:nt], p.blmax_TT[:nt], p.plmin_TT, p.bin_w_TT)
        self.Be = binmat(p.blmin[:ne], p.blmax[:ne], p.plmin, p.bin_w)
        self.y = p.X_data
        self.W = np.linalg.cholesky((p.fisher + p.fisher.T) / 2).T
        self.lens = None
        if lensing:
            import act_dr6_lenslike as a
            with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
                warnings.simplefilter("ignore")
                d = a.load_data("actplanck_baseline", ddir=ACT, lens_only=True, like_corrections=False)
            self.lens = (np.vstack([d["binmat_act"], d["binmat_planck"]]), d["data_binned_clkk"],
                         np.linalg.cholesky(d["cinv"]).T)

    def run(self, p):
        h, ob, oc, tau, logA, ns, cal = p[:7]
        w0, wa = p[7:9] if len(p) > 7 else (-1.0, 0.0)
        c = camb.set_params(H0=100 * h, ombh2=ob, omch2=oc, mnu=MNU, tau=tau, As=1e-10 * np.exp(logA), ns=ns,
                            dark_energy_model="ppf", w=w0, wa=wa, lmax=LMAX, lens_potential_accuracy=1,
                            halofit_version="mead2016")
        r = camb.get_results(c)
        cl = r.get_cmb_power_spectra(c, CMB_unit="muK", raw_cl=True, lmax=LMAX, spectra=["total", "lens_potential"])
        T = cl["total"] / cal ** 2
        v = np.concatenate([self.Bt @ T[:, 0], self.Be @ T[:, 3], self.Be @ T[:, 1]])
        out = [self.W @ (v - self.y), [(tau - TAU[0]) / TAU[1], (cal - 1) / .0025]]
        if self.lens:
            M, d, W = self.lens
            L = np.arange(LMAX + 1)
            kk = cl["lens_potential"][:, 0] * (L * (L + 1.)) ** 2 / 4
            out.append(W @ (M @ kk[:M.shape[1]] - d))
        return np.concatenate(out), r
