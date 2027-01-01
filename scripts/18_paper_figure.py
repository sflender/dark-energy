"""Figure 1 of paper/timescape.tex, and the common shift quoted there."""
import importlib.util
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sp = importlib.util.spec_from_file_location("c", "scripts/17_paper_checks.py")
c = importlib.util.module_from_spec(sp); sp.loader.exec_module(c); A, M = c.A, c.M
fo, om = c.out["exact_timescape"][1], c.out["exact_lcdm"][1]
def common(s):                                          # every timescape F_AP multiplied by 1+s
    T = c.G["timescape"].copy(); T[..., 0] *= 1 + s; return c.exact(c.v, T).sum(-1).min()
print("timescape chi2 with a common F_AP shift:", {s: round(common(s / 100), 1) for s in range(-12, 1, 1)})
z = np.linspace(.3, 2.5, 300); l = np.log1p(z)
f = lambda m, p: np.interp(l, M.x, M.dist(m, p)[0]) / np.interp(l, M.x, M.dist(m, p)[1])
b = f("lcdm", om); at = lambda q: np.interp(q, z, b)
t = A.th("timescape", fo); print("data/timescape-1 %", (100 * (A.F / t - 1)).round(1), "error %", (100 * A.E / A.F).round(1))
INK, MUT = "#0b0b0b", "#52514e"; BL, OR = "#257de0", "#f47230"
plt.rcParams.update({"font.family": "serif", "font.size": 9, "mathtext.fontset": "cm", "axes.edgecolor": MUT, "axes.linewidth": .6})
fig, a = plt.subplots(figsize=(3.4, 2.75))
B = np.array([f("timescape", p) / b for p in np.linspace(.60, .85, 26)])
a.fill_between(z, B.min(0), B.max(0), color=OR, alpha=.18, lw=0, label=r"Timescape, $0.60\leq f_{v0}\leq0.85$")
a.plot(z, f("timescape", fo) / b, color=OR, lw=1.8, label=rf"Timescape best fit, $f_{{v0}}={fo:.2f}$")
a.axhline(1, color=BL, lw=1.8, label=rf"$\Lambda$CDM best fit, $\Omega_m={om:.2f}$")
a.errorbar(A.zs, A.F / at(A.zs), A.E / at(A.zs), fmt="o", ms=4.5, color=INK, lw=1.1, label="DESI DR2 BAO")
q = 39.32 / 8.600 / at(2.33)
a.errorbar([2.39], [q], [.010 * q], fmt="s", ms=4.5, mfc="white", color=INK, lw=1.1, label=r"DESI DR2 Ly$\alpha$ full shape")
a.set(xlabel="Redshift $z$", ylabel=r"$F_{\rm AP}\,/\,F_{\rm AP}^{\Lambda{\rm CDM}}$", xlim=(.35, 2.5), ylim=(.90, 1.27))
a.spines[["top", "right"]].set_visible(False); a.tick_params(width=.6, colors=MUT, labelcolor=INK); a.grid(axis="y", lw=.4, color="#e1e0d9"); a.set_axisbelow(True)
a.legend(fontsize=7, frameon=True, framealpha=1, edgecolor="none", borderpad=.1, loc="upper right", labelspacing=.35)
fig.tight_layout(pad=.3); fig.savefig("paper/fap.pdf"); fig.savefig("/tmp/claude-0/s/544673140939/scratchpad/fap.png", dpi=220)
