"""Analysis helpers for slab_scatter output (float32 records of 9 values)."""
import numpy as np

MMU = 0.1056584  # GeV/c^2
# radiation length (cm) and density (g/cm3) as printed by Geant4 11.4.3; composition: (Z, A, weight fraction)
MAT = {
    "G4_WATER": (36.083, 1.0, [(1, 1.008, .111894), (8, 15.999, .888106)]),
    "G4_BONE_CORTICAL_ICRP": (14.0595, 1.92, [(1, 1.008, .034), (6, 12.011, .155), (7, 14.007, .042), (8, 15.999, .435),
        (11, 22.990, .001), (12, 24.305, .002), (15, 30.974, .103), (16, 32.06, .003), (20, 40.078, .225)]),
    "G4_Al": (8.8963, 2.699, [(13, 26.9815, 1.)]),
    "G4_Fe": (1.7575, 7.874, [(26, 55.845, 1.)]),
    "G4_Pb": (0.56125, 11.35, [(82, 207.2, 1.)]),
    "G4_U": (0.31663, 18.95, [(92, 238.029, 1.)]),
}


def load(path):
    a = np.fromfile(path, dtype=np.float32).reshape(-1, 9).astype(np.float64)
    return dict(zip(("pin", "pout", "ux", "uy", "uz", "x", "y", "flag", "nsteps"), a.T))


def highland(p, mat, x_cm):
    b = p / np.sqrt(p**2 + MMU**2); t = x_cm / MAT[mat][0]
    return 0.0136 / (b * p) * np.sqrt(t) * (1 + 0.038 * np.log(t / b**2))


def moliere_pars(p, mat, x_cm):
    """chi_c^2 and Omega = chi_c^2/chi_a^2 (Lynch & Dahl 1991); compounds are
    combined element by element with weights w Z(Z+1)/A."""
    _, rho, comp = MAT[mat]; pm = 1e3 * p; b = p / np.sqrt(p**2 + MMU**2)
    wt = np.array([w * Z * (Z + 1) / A for Z, A, w in comp])
    lna = sum(k * np.log(2.007e-5 * Z**(2/3) * (1 + 3.34 * (Z / 137.036 / b)**2) / pm**2) for k, (Z, _, _) in zip(wt, comp)) / wt.sum()
    c2 = 0.157 * wt.sum() * x_cm * rho / (pm * b)**2
    return c2, c2 / np.exp(lna)


def gauss_width(c2, om, F=0.98):
    v = 0.5 * om / (1 - F)
    return np.sqrt(c2 / (1 + F**2) * ((1 + v) / v * np.log(1 + v) - 1))


def lynch_dahl(p, mat, x_cm, F=0.98):
    return gauss_width(*moliere_pars(p, mat, x_cm), F)


def y0_expected(p, mat, x_cm, F=0.98):
    """Core width of the lateral displacement (cm) in the same theory: a deflection
    at distance s from the exit shifts the exit point by s*theta, so chi_c^2 -> x^2 chi_c^2/3
    and ln chi_a^2 -> ln(x^2 chi_a^2) - 2/3."""
    c2, om = moliere_pars(p, mat, x_cm)
    return x_cm * gauss_width(c2 / 3, om * np.exp(2/3) / 3, F)


def core_width(v, F=0.98, nb=40):
    """Gaussian width of the central fraction F: weighted parabola fit to log(counts)."""
    lo, hi = np.percentile(v, [50 * (1 - F), 50 * (1 + F)])
    h, e = np.histogram(v, nb, (lo, hi)); c = 0.5 * (e[1:] + e[:-1]); g = h > 0
    a = np.polyfit(c[g], np.log(h[g]), 2, w=np.sqrt(h[g]))[0]
    return np.sqrt(-0.5 / a) if a < 0 else np.nan


def tracks(d, x_cm, angle_deg=0.0):
    """Projected angles and offsets (mm) about the incident direction, for muons leaving
    the downstream face; path length in mm."""
    k = d["flag"] == 0; s, c = np.sin(np.radians(angle_deg)), np.cos(np.radians(angle_deg)); T = 10 * x_cm
    ux, uy, uz = d["ux"][k], d["uy"][k], d["uz"][k]
    u1, u2, ud = c * ux - s * uz, uy, s * ux + c * uz
    rx, ry = d["x"][k] - T * s / c, d["y"][k]
    t1, t2 = u1 / ud, u2 / ud
    along = rx * s
    return dict(p=d["pin"][k], pout=d["pout"][k], a1=np.arctan2(u1, ud), a2=np.arctan2(u2, ud), t1=t1, t2=t2,
                y1=rx * c - along * t1, y2=ry - along * t2, path=T / c, nsteps=d["nsteps"][k])


def poca_depth(t):
    """Depth of the point of closest approach along the incident line / path length."""
    r2 = t["t1"]**2 + t["t2"]**2; g = r2 > 0
    return 1 - ((t["y1"] * t["t1"] + t["y2"] * t["t2"])[g] / r2[g]) / t["path"]


def boot(f, n, nb, rng):
    return np.std([f(rng.integers(0, n, n)) for _ in range(nb)], ddof=1)
