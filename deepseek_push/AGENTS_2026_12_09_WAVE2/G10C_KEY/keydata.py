"""
G10C_KEY / keydata.py -- data loader for the key test.

Reads only committed on-disk inputs.  The HUD loader is UDP1's (lines 224-238) copied
row for row; the SPARC loader is UDP1's (lines 249-268) and G10C_BIAS's sparc_rows()
copied row for row.  Nothing is re-derived; the chain is reproduced and checked against
the committed medians before any key is fitted.

Canonical  a0 = 9.360324825027975e-11 m/s^2
Alt        a0 = 1.1312035414413022e-10 m/s^2
Footings are never pooled.
"""
import os, math, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DATA = os.path.join(REPO, "real_research", "data")

G, MSUN, KPC, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
FOOTS = ("canonical", "alt")
GR_DEF, MSUN_R, MLR = 0.35, 4.65, 0.77
LN10 = math.log(10.0)

# UDP1's FRIDA exclusion (nil: these 12 are routed into the FRIDA rows, not the 105)
I_FR = {"AGC 103435": (30, 11), "AGC 114905": (31, 4), "AGC 121790": (37, 3),
        "AGC 189096": (43, 3), "AGC 198477": (49, 4), "AGC 198540": (27, 5),
        "AGC 219199": (24, 7), "AGC 226721": (50, 5), "AGC 238961": (43, 6),
        "AGC 238984": (45, 7), "AGC 242019": (64, 3), "AGC 258576": (55, 2)}


def gl(y):
    """the law's algebraic boost, in units of gN (UDP1 line 44)"""
    y = np.asarray(y, float)
    return 0.5 * y + np.sqrt(0.25 * y * y + y)


def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-14)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def load_huds():
    """the 105 HUDs, UDP1's R2 rows, with the raw columns kept for the keys"""
    rows, hdr = [], None
    fn = os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        if ln.startswith("#") or not ln.strip():
            continue
        p = [x.strip() for x in ln.rstrip("\n").split("\t")]
        if hdr is None:
            hdr = {h: i for i, h in enumerate(p)}
            continue
        if not p[0].isdigit():
            continue
        nm = "AGC " + p[hdr["AGC"]]
        if nm in I_FR:
            continue
        W, eW, D, lhi, rh, Mg, Ag = (float(p[hdr[k]]) for k in
                                     ("W50", "e_W50", "Dist", "logMHI", "rh", "gMAG", "Ag"))
        mug0 = float(p[hdr["mug0"]])
        Lr = 10 ** (-0.4 * (Mg - Ag - GR_DEF - MSUN_R))
        Mst = MLR * Lr
        Mgas = 1.33 * 10 ** lhi
        rows.append(dict(
            name=nm, W50=W, eW=eW, dist=D, logMHI=lhi, rh=rh, Ag=Ag, mug0=mug0,
            Mstar=Mst, Mgas=Mgas, Vobs=W / (2 * 0.866), Rout=3 * rh,
            s_meas=math.sqrt(((2 / LN10) * eW / W) ** 2 + 0.27 ** 2),
            Sigma_star=Mst / (2 * math.pi * (rh * 1e3) ** 2),
        ))
    return rows


SPCOLS = ("name T D e_D f_D Inc e_Inc L e_L Reff SBeff Rdisk SBdisk MHI RHI Vflat e_Vflat Q Ref").split()


def load_sparc_cat():
    """SPARC master table, whitespace split exactly as UDP1 / G10C_BIAS do it"""
    SP = {}
    fn = os.path.join(DATA, "SPARC_Lelli2016c.mrt")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        p = ln.split()
        if len(p) < 19:
            continue
        try:
            SP[p[0]] = dict(D=float(p[2]), inc=float(p[5]), L36=float(p[7]),
                            Reff=float(p[9]), SBeff=float(p[10]), SBd=float(p[12]),
                            MHI=float(p[13]), Vflat=float(p[15]), Q=int(p[17]))
        except ValueError:
            continue
    return SP


def load_sparc(require_lowq=True, incmin=30.0):
    """SPARC rows on UDP1's chain: Q<3, i>=30, outer 3 tabulated radii"""
    SP = load_sparc_cat()
    rows = []
    for nm, s in sorted(SP.items()):
        if require_lowq and (s["Q"] >= 3 or s["inc"] < incmin):
            continue
        fn = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(fn):
            continue
        a = np.loadtxt(fn, comments="#")
        if a.ndim < 2 or len(a) < 3:
            continue
        a = a[-3:]
        R = a[:, 0] * KPC
        Vo, eV = a[:, 1] * 1e3, a[:, 2] * 1e3
        Vg, Vd, Vb = a[:, 3] * 1e3, a[:, 4] * 1e3, a[:, 5] * 1e3
        gNv = np.maximum((Vg * np.abs(Vg) + 0.5 * Vd ** 2 + 0.7 * Vb ** 2) / R, 1e-16)
        rows.append(dict(name=nm, R=R / KPC, Vo=Vo, eV=eV, Vg=Vg, Vd=Vd, Vb=Vb,
                         gNv=gNv, gobs=Vo ** 2 / R, inc=s["inc"], L36=s["L36"],
                         Reff=s["Reff"], SBeff=s["SBeff"], SBd=s["SBd"],
                         MHI=s["MHI"], Vflat=s["Vflat"]))
    return rows


def hud_row_pred(r, a0):
    """UDP1's point-mass chain on a HUD row.  Returns (D, s, nu, y)"""
    Mb = r["Mstar"] + r["Mgas"]
    Rm = r["Rout"] * KPC
    gN = G * Mb * MSUN / Rm ** 2
    y = gN / a0
    gB = float(gl(y)) * a0
    gobs = (r["Vobs"] * 1e3) ** 2 / Rm
    D = math.log10(gobs / gB)
    s = math.sqrt(r["s_meas"] ** 2 + 0.10 ** 2)
    return D, s, float(nu(y)), float(y)


def sparc_row_pred(r, a0):
    """UDP1's SPARC chain: mean of log10(gobs/gB) over the outer 3 radii"""
    gB = gl(r["gNv"] / a0) * a0
    D = float(np.mean(np.log10(r["gobs"] / gB)))
    sm = float(np.median((2 / LN10) * r["eV"] / r["Vo"]))
    s = math.sqrt(sm ** 2 + 0.10 ** 2)
    y = float(np.mean(r["gNv"] / a0))
    return D, s, float(nu(y)), y


def boot_median(vals, sds, nb=4000, seed=11):
    """UDP1's boot_median, copied"""
    rng = np.random.default_rng(seed)
    vals = np.asarray(vals, float); sds = np.asarray(sds, float)
    n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n)
        meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(np.median(vals)), ci95=[float(q[0]), float(q[2])], n=int(n))
