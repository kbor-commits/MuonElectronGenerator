"""Per-bin widths, Tables 4 and 5, Fig. 4 and fig-independent checks.
Usage: python make_main.py RUNS OUT   (RUNS holds main/ and phys/ written by run_all.sh)"""
import os, sys, numpy as np, pandas as pd, matplotlib; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ana import load, highland, lynch_dahl, y0_expected, core_width
R, OUT = sys.argv[1:3]
edges = np.logspace(np.log10(0.1), np.log10(200), 41)

def table(path, m, nb, rng):
    d = load(path); ok = d["flag"] == 0; p = d["pin"]; rows = []
    tx, ty = np.arctan2(d["ux"], d["uz"]), np.arctan2(d["uy"], d["uz"])
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = ok & (p >= lo) & (p < hi); n = int(s.sum())
        if n < 400: continue
        a, b, xa, ya = tx[s], ty[s], d["x"][s], d["y"][s]
        th, pos = np.r_[a, b], np.r_[xa, ya]; w = core_width(th); y0 = core_width(pos); bw, by = [], []
        for _ in range(nb):
            i = rng.integers(0, n, n); bw.append(core_width(np.r_[a[i], b[i]])); by.append(core_width(np.r_[xa[i], ya[i]]))
        pm = float(np.median(p[s])); hl, ld = highland(pm, m, 1.), lynch_dahl(pm, m, 1.); c = np.abs(th) < 3 * w
        rows.append(dict(material=m[3:], p_lo=lo, p_hi=hi, p_median=pm, n_muons=n, theta0_mrad=1e3*w, theta0_err_mrad=1e3*np.std(bw, ddof=1),
            highland_mrad=1e3*hl, lynchdahl_mrad=1e3*ld, y0_mm=y0, y0_err_mm=np.std(by, ddof=1), rho=np.corrcoef(th[c], pos[c])[0, 1],
            tail3=np.mean(np.abs(th) > 3 * w), r_HL=w/hl, r_HL_err=np.std(bw, ddof=1)/hl, r_LD=w/ld, r_y0_self=y0*np.sqrt(3)/(10*w)))
    return pd.DataFrame(rows)

def summary(t):
    t = t[(t.p_median >= 1) & (t.p_median <= 30)]; w = 1 / t.r_HL_err**2; a = lambda v: (w * v).sum() / w.sum()
    return dict(n_bins=len(t), G4_HL=a(t.r_HL), err=w.sum()**-.5, G4_LD=a(t.r_LD), LD_min=t.r_LD.min(), LD_max=t.r_LD.max(),
                y0_self=t.r_y0_self.mean(), rho=t.rho.mean(), tail3=t.tail3.mean())

rng = np.random.default_rng(20261227); mats = ["G4_Al", "G4_Fe", "G4_Pb"]
T = pd.concat([table(f"{R}/main/{m}.bin", m, 200, rng) for m in mats]); T.to_csv(f"{OUT}/slab_theta0_bins.csv", index=False)
S = [dict(constructor="default", material=m[3:], **summary(T[T.material == m[3:]])) for m in mats]
S += [dict(constructor=f"option{o}", material=m[3:], **summary(table(f"{R}/phys/opt{o}_{m}.bin", m, 100, rng))) for o in (3, 4) for m in mats]
S = pd.DataFrame(S).sort_values(["material", "constructor"]); S.to_csv(f"{OUT}/physics_constructor_comparison.csv", index=False)
print(S.round(4).to_string(index=False)); b = T[(T.p_lo <= 1) & (T.p_hi > 1)]; print(b[["material", "n_muons", "theta0_mrad", "theta0_err_mrad", "highland_mrad", "lynchdahl_mrad"]].round(3).to_string(index=False))
pp = np.logspace(-1, np.log10(110), 200); print("Molière y0 core / (x theta0/sqrt3), all materials, 1-30 GeV/c:")
for m in ("G4_WATER", "G4_BONE_CORTICAL_ICRP", "G4_Al", "G4_Fe", "G4_Pb", "G4_U"):
    print(m, [round(float(np.mean(y0_expected(np.array([1., 3., 30.]), m, x) * np.sqrt(3) / (x * lynch_dahl(np.array([1., 3., 30.]), m, x)))), 4) for x in (.3, 1., 10.)])

cols = {"Al": "#2a78d6", "Fe": "#1baf7a", "Pb": "#eb6834"}
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(3, 1, figsize=(3.5, 5.0), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1, 1], hspace=0.08))
for m, c in cols.items():
    t = T[T.material == m]; k = dict(fmt="o", ms=2.5, color=c)
    ax[0].errorbar(t.p_median, t.theta0_mrad, yerr=t.theta0_err_mrad, label=m, **k)
    ax[0].plot(pp, 1e3 * highland(pp, "G4_" + m, 1.), color=c, lw=1); ax[0].plot(pp, 1e3 * lynch_dahl(pp, "G4_" + m, 1.), color=c, lw=1, ls=":")
    ax[1].errorbar(t.p_median, t.r_HL, yerr=t.r_HL_err, **k); ax[2].errorbar(t.p_median, t.r_LD, yerr=t.theta0_err_mrad / t.lynchdahl_mrad, **k)
ax[0].plot([], [], color="0.3", lw=1, label="Highland"); ax[0].plot([], [], color="0.3", lw=1, ls=":", label="Lynch–Dahl")
ax[0].set(xscale="log", yscale="log", ylabel=r"$\theta_0$ (mrad)"); ax[0].legend(loc="lower left", ncol=2, handlelength=1.6)
for a, h, l in ((ax[1], .11, "Highland"), (ax[2], .02, "Lynch–Dahl")):
    a.axhspan(1 - h, 1 + h, color="0.88", zorder=0); a.axhline(1, color="0.4", lw=0.7); a.set(ylim=(0.85, 1.42), ylabel="Geant4 /\n" + l)
ax[2].set_xlabel(r"Incident momentum $p$ (GeV/$c$)")
fig.savefig("fig_slab_theta0.png"); plt.close(fig)
