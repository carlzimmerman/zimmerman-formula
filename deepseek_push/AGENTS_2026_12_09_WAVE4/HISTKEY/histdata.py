"""
HISTKEY / histdata.py -- loaders for the history-key test.

Reads only committed on-disk inputs.  The HUD loader and the SPARC chain are
copied row for row from G10C_KEY's keydata.py (which was itself UDP1's
HUD/SPARC loader); the 2M++ interpolation is copied from
prep_2026/a0_line/cosmicweb_match.py.  Nothing is re-derived or re-fitted.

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
H_LITTLE = 0.73

# UDP1's FRIDA exclusion (these 12 are routed into the FRIDA rows, not the 105)
I_FR = {"AGC 103435": (30, 11), "AGC 114905": (31, 4), "AGC 121790": (37, 3),
        "AGC 189096": (43, 3), "AGC 198477": (49, 4), "AGC 198540": (27, 5),
        "AGC 219199": (24, 7), "AGC 226721": (50, 5), "AGC 238961": (43, 6),
        "AGC 238984": (45, 7), "AGC 242019": (64, 3), "AGC 258576": (55, 2)}


def gl(y):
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
        W, eW, D, lhi, rh, Mg, Ag, Ar, gr, egr = (float(p[hdr[k]]) for k in
                                                  ("W50", "e_W50", "Dist", "logMHI", "rh", "gMAG",
                                                   "Ag", "Ar", "g-r", "e_g-r"))
        mug0 = float(p[hdr["mug0"]])
        ra, dec = float(p[hdr["RAJ2000"]]), float(p[hdr["DEJ2000"]])
        Lr = 10 ** (-0.4 * (Mg - Ag - GR_DEF - MSUN_R))
        Mst = MLR * Lr
        Mgas = 1.33 * 10 ** lhi
        rows.append(dict(
            name=nm, W50=W, eW=eW, dist=D, logMHI=lhi, rh=rh, Ag=Ag, Ar=Ar,
            gr=gr, egr=egr, gr0=gr - (Ag - Ar), mug0=mug0, ra=ra, dec=dec,
            Mstar=Mst, Mgas=Mgas, Vobs=W / (2 * 0.866), Rout=3 * rh,
            s_meas=math.sqrt(((2 / LN10) * eW / W) ** 2 + 0.27 ** 2),
            Sigma_star=Mst / (2 * math.pi * (rh * 1e3) ** 2),
        ))
    return rows


SPCOLS = ("name T D e_D f_D Inc e_Inc L e_L Reff SBeff Rdisk SBdisk MHI RHI Vflat e_Vflat Q Ref").split()


def load_hiw1():
    """the committed HIW1 per-row chain for the 105 HUDs (D_B_can_central, D_N_central).

    G10C_KEY's baseline is these rows, not a re-derivation: the row's boost is read off
    its own committed chain, nu = 10^(D_N - D_B)."""
    out = {}
    fn = os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team", "hiw1_table.csv")
    for r in csv.DictReader(open(fn)):
        if r.get("set") != "HUD":
            continue
        out[r["name"]] = dict(DB=float(r["D_B_can_central"]), DN=float(r["D_N_central"]),
                              W50=float(r["W50"]), Vc=float(r["Vc_central"]))
    return out



def load_sparc_cat():
    SP = {}
    fn = os.path.join(DATA, "SPARC_Lelli2016c.mrt")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        p = ln.split()
        if len(p) < 19:
            continue
        try:
            SP[p[0]] = dict(T=int(p[1]), D=float(p[2]), inc=float(p[5]), L36=float(p[7]),
                            Reff=float(p[9]), SBeff=float(p[10]), Rdisk=float(p[11]),
                            SBd=float(p[12]), MHI=float(p[13]), RHI=float(p[14]),
                            Vflat=float(p[15]), Q=int(p[17]))
        except ValueError:
            continue
    return SP


def load_sparc(require_lowq=True, incmin=30.0):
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
                         Reff=s["Reff"], SBeff=s["SBeff"], Rdisk=s["Rdisk"],
                         SBd=s["SBd"], MHI=s["MHI"], RHI=s["RHI"], Vflat=s["Vflat"]))
    return rows


def hud_row_pred(r, a0):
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
    gB = gl(r["gNv"] / a0) * a0
    D = float(np.mean(np.log10(r["gobs"] / gB)))
    sm = float(np.median((2 / LN10) * r["eV"] / r["Vo"]))
    s = math.sqrt(sm ** 2 + 0.10 ** 2)
    y = float(np.mean(r["gNv"] / a0))
    return D, s, float(nu(y)), y


# ---------------------------------------------------------------- 2M++ (Carrick+2015)
def galactic_lb(ra_deg, dec_deg):
    ragp, degp, lcp = np.radians(192.85948), np.radians(27.12825), np.radians(122.93192)
    r, d = np.radians(ra_deg), np.radians(dec_deg)
    sb = np.sin(degp) * np.sin(d) + np.cos(degp) * np.cos(d) * np.cos(r - ragp)
    b = np.arcsin(np.clip(sb, -1, 1))
    y = np.cos(d) * np.sin(r - ragp)
    x = np.cos(degp) * np.sin(d) - np.sin(degp) * np.cos(d) * np.cos(r - ragp)
    l = (lcp - np.arctan2(y, x)) % (2 * np.pi)
    return np.degrees(l), np.degrees(b)


_CUBE = None


def cube():
    global _CUBE
    if _CUBE is None:
        _CUBE = np.load(os.path.join(DATA, "twompp_density.npy"))
    return _CUBE


def delta_2mpp(ra, dec, D, h=H_LITTLE, cub=None):
    """1+delta at a galaxy's real-space position from the Carrick+2015 2M++ cube.
    Galactic-Cartesian Mpc/h grid, LG at cell [128,128,128], spacing 400/256 Mpc/h."""
    if cub is None:
        cub = cube()
    if D is None or not np.isfinite(D) or D <= 0:
        return None
    l, b = galactic_lb(ra, dec)
    l, b = np.radians(l), np.radians(b)
    dh = D * h
    sp = 400.0 / 256.0
    X, Y, Z = dh * np.cos(b) * np.cos(l), dh * np.cos(b) * np.sin(l), dh * np.sin(b)
    i, j, k = int(round(X / sp)) + 128, int(round(Y / sp)) + 128, int(round(Z / sp)) + 128
    if not (0 <= i < 257 and 0 <= j < 257 and 0 <= k < 257):
        return None
    return 1.0 + float(cub[i, j, k])


def load_sparc_env():
    """committed per-galaxy 2M++ match (prep_2026/a0_line/cosmicweb_match.py output)"""
    out = {}
    fn = os.path.join(DATA, "sparc_cosmicweb_match.csv")
    for r in csv.DictReader(open(fn)):
        try:
            out[r["name"]] = dict(ra=float(r["RA_deg"]), dec=float(r["Dec_deg"]),
                                  D=float(r["D_Mpc"]), onepd=float(r["onepd_2mpp"]),
                                  env=r["env_class"])
        except (ValueError, KeyError):
            continue
    return out


# ---------------------------------------------------------------- RC3 colours (B-VT), name match
def _rc3_key(s):
    s = s.upper().replace(" ", "")
    for pref in ("NGC", "UGC", "UGCA", "IC", "ESO", "PGC", "DDO", "MCG"):
        if s.startswith(pref):
            rest = s[len(pref):]
            # split on '-' keeping suffix, strip leading zeros in each numeric group
            parts = rest.replace("+", "-").split("-")
            parts = [p.lstrip("0") or "0" for p in parts if p != ""]
            return pref + "-".join(parts)
    return s


def load_rc3():
    out = {}
    fn = os.path.join(DATA, "rc3_devaucouleurs1991_colors.tsv")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.rstrip("\n").split("\t")
        if len(p) < 10 or p[0] == "_RAJ2000":
            continue
        try:
            bv = float(p[8])
        except (ValueError, IndexError):
            continue
        for nm in (p[2].strip(), p[3].strip()):
            if not nm:
                continue
            k = _rc3_key(nm)
            if k and k not in out:
                out[k] = bv
    return out
