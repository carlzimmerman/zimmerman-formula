#!/usr/bin/env python3
"""FMC5 Part 4 (FROZEN_CRITERIA.md 1a0ba968cd, DEPARTURES D1): hysteresis, which phase a system ends in. POST HOC,
information only. Spherical model: collisionless cold shells (sticky shells for the fluid repeat), baryon shells captured
into a central Hernquist galaxy, Lambda, a standing clock (A = peculiar field), P slaved to A through Part 2's equation
with branch memory, the cold field's force -grad U applied as an exact energy step.
  python3 -I -B fmc5_p4.py ka                  -> work/p4_ka.json (KA-E, KA-node, masses)
  python3 -I -B fmc5_p4.py run <shard> <n>     -> work/p4_parts_<shard>.jsonl
  python3 -I -B fmc5_p4.py one <job-id>        -> prints one run (development)
  python3 -I -B fmc5_p4.py grade               -> fmc5_p4.out / fmc5_p4.json
Units: kpc, Gyr, Msun. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. No download."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work"); os.makedirs(WORK, exist_ok=True)
DATA = os.path.join(REPO, "real_research", "data")
# ---------------- constants (FMC1's), converted to kpc / Gyr / Msun
G = 6.6743e-11; MS = 1.98847e30; MPC = 3.0857e22; KPCM = MPC / 1e3; GYR = 3.15576e16
A0SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt"); X = 5.41
H0SI = 67.4e3 / MPC; OM = 1 - 0.6847; OL = 0.6847; FS = X / (1 + X); FB = 1 / (1 + X)
Gk = G * MS * GYR ** 2 / KPCM ** 3
def acc(a_si): return a_si * GYR ** 2 / KPCM
def vel(v_si): return v_si * GYR / KPCM
H0 = H0SI * GYR
RHO_M0 = 3 * H0 ** 2 / (8 * math.pi * Gk) * OM
A0 = {f: acc(A0SI[f]) for f in FOOTS}
VSTAR = {f: vel(A0SI[f] / (10 * (1 + X) * H0SI)) for f in FOOTS}
KMS = vel(1e3)
ZI = 30.0
ZSNAP = (10, 8, 6, 5, 4, 3, 2.5, 2, 1.5, 1, 0.75, 0.5, 0.25, 0)

# ---------------- background: t(a), D(a) (matter + Lambda; radiation neglected for z <= 30, stated)
def E(a): return math.sqrt(OM / a ** 3 + OL)
def t_of_a(a): return quad(lambda b: 1 / (b * H0 * E(b)), 0, a, limit=200)[0]
_ag = np.geomspace(1e-3, 3.0, 3000); _tg = np.array([t_of_a(a) for a in _ag])
def a_of_t(t): return float(np.exp(np.interp(t, _tg, np.log(_ag))))
T0 = t_of_a(1.0)
def _Dun(a): return 2.5 * OM * E(a) * quad(lambda b: 1 / (b * E(b)) ** 3, 0, a, limit=200)[0]
_D1 = _Dun(1.0)
_Dg = np.array([_Dun(a) / _D1 for a in _ag])
def D(z): return float(np.interp(1 / (1 + z), _ag, _Dg))
def fgrow(z):
    a = 1 / (1 + z); h = 1e-4; return (math.log(_Dun(a * (1 + h))) - math.log(_Dun(a * (1 - h)))) / (2 * h)
def t_of_D(Dv):
    if Dv > _Dg[-1]: return None
    return float(np.interp(Dv, _Dg, _tg))

# ---------------- layout radii (FMC1's radii(), copied)
L = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz"))
LMG = L["LMG"]; FL = list(L["foots"]); VL = list(L["variants"]); IZ0 = int(np.argmin(np.abs(L["ZG"] - 0.0)))
def node(f, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FL.index(f), VL.index("c")
    return {k: float(L[k][fi, vi, i, IZ0]) for k in ("xs", "xta", "xf", "xset", "mode", "rM")}
def rM_si(Mb, f): return math.sqrt(G * Mb * MS / A0SI[f])
def radii_si(f, Mb):
    p = node(f, math.log10(Mb)); r = rM_si(Mb, f); rta = p["xta"] * r
    R3 = 0.535 * p["xf"] * r if int(round(p["mode"])) == 0 else p["xset"] * r
    if R3 >= rta: R3 = rta / 2
    return R3, rta

# ---------------- representative group and cluster masses (FMC1's loaders, copied)
def groups():
    out = []
    for ln in open(os.path.join(DATA, "lovisari2015_groups.tsv")):
        if ln.startswith("#") or ln.startswith("name") or not ln.strip(): continue
        c = ln.rstrip("\n").split("\t"); out.append(float(c[8]) * 1e12)
    return out
def xcop():
    from astropy.io import fits
    R5 = json.load(open(os.path.join(DATA, "xcop", "xcop_r500_ettori2019.json"))); out = []
    for nm, d in R5.items():
        if not os.path.isdir(os.path.join(DATA, "xcop", nm)): continue
        fg = fits.open(os.path.join(DATA, "xcop", nm, f"{nm}_fgas_profile.fits"))[1].data
        mg = float(np.exp(np.interp(0.0, np.log(fg["RADIUS"]), np.log(fg["MGAS"]))))
        msf = os.path.join(DATA, "xcop", nm, f"{nm}_mstar.fits")
        if os.path.exists(msf):
            ms = fits.open(msf)[1].data; mg += float(np.exp(np.interp(0.0, np.log(ms["RADIUS"]), np.log(ms["MSTAR"]))))
        out.append(mg)
    return out
def system_masses():
    return {"g1e8": (1e8, 6.0), "g1e9": (1e9, 5.0), "g1e10": (1e10, 4.0), "g1e11": (1e11, 3.0), "g1e12": (1e12, 2.0),
            "group": (float(np.median(groups())), 1.0), "cluster": (float(np.median(xcop())), 0.5)}

# ---------------- P equation phi(y) = gamma per key (y = p / s, s = p_b for P_S2, a0 otherwise)
def S2(y): return y * y / (1 + y * y)
def crit_table(eps):
    """critical points of phi(y; R) = eps y^2/(1 - eps y) + R y/(1+y^2)^2 for a log grid of R."""
    Rg = np.logspace(-8, 16, 2401); yg = np.geomspace(1e-6, (1 / eps) * (1 - 1e-9), 6000)
    d_law = eps * (2 * yg - eps * yg ** 2) / (1 - eps * yg) ** 2; d_key = (1 - 3 * yg ** 2) / (1 + yg ** 2) ** 3
    y1 = np.full(Rg.size, np.nan); y2 = np.full(Rg.size, np.nan)
    for i, R in enumerate(Rg):
        dd = d_law + R * d_key; s = np.nonzero((dd[:-1] > 0) & (dd[1:] <= 0))[0]
        if len(s):
            y1[i] = yg[s[0]]; s2 = np.nonzero((dd[:-1] <= 0) & (dd[1:] > 0))[0]; s2 = s2[s2 > s[0]]
            y2[i] = yg[s2[0] + 1] if len(s2) else np.nan
            y1[i] = yg[s[0]]
    return Rg, y1, y2

class Run:
    def __init__(s, job):
        s.job = job; f = job["foot"]; s.f = f; s.a0 = A0[f]
        Mb, zc = job["Mb"], job["zc"]; s.Mb = Mb; s.Msys = (1 + X) * Mb
        s.key = job["key"]; s.vb = job["vb_x"] * VSTAR[f]; s.sign = job.get("sign", 1.0); s.sticky = job.get("sticky", False)
        s.scale = s.a0 / job["pb_div"]                                   # p_b (P_S2) or a_b (AKEY)
        s.rM = math.sqrt(Gk * Mb / s.a0); s.ah = 0.3 * s.rM
        # shells (D1: cored initial profile)
        dLs = 1.686 / D(zc); Di = D(ZI)
        Mout = s.Msys * (dLs / 0.5) ** 3
        N = job.get("N", 600)
        Me = np.geomspace(1e-3 * s.Msys, Mout, N + 1); dM = np.diff(Me); Mmid = 0.5 * (Me[:-1] + Me[1:])
        dM = np.concatenate([[Me[0]], dM]); Mmid = np.concatenate([[0.5 * Me[0]], Mmid])
        dL = dLs * (Mmid / s.Msys) ** (-1 / 3); di = np.minimum(dL * Di, 0.5)
        s.di_sys = float(min(dLs * Di, 0.5)); s.cap_bites_at_sys = bool(dLs * Di > 0.5)
        ai = 1 / (1 + ZI); Hi = H0 * E(ai); fi = fgrow(ZI)
        x = (3 * Mmid / (4 * math.pi * RHO_M0)) ** (1 / 3)
        r = ai * x * (1 - di / 3); v = Hi * r * (1 - fi * di / 3)
        tcs = []
        for d0 in di / Di:
            tc = t_of_D(1.686 / d0); tcs.append(tc if tc is not None else 2 * T0)
        tcs = np.minimum(np.array(tcs), 2 * T0)
        rta = (Gk * Mmid * (tcs / 2) ** 2 * 8 / math.pi ** 2) ** (1 / 3)
        Lm = np.sqrt(0.2 * Gk * Mmid * rta)
        s.xout = float(x[-1])
        s.rc, s.vc, s.mc, s.Lc, s.lagc = r.copy(), v.copy(), FS * dM, Lm.copy(), np.arange(N + 1)
        s.turned_c = np.zeros(N + 1, bool)   # D3: L acts only after the shell's first turnaround
        s.rb, s.vb_, s.mb, s.Lb = r.copy(), v.copy(), FB * dM, Lm.copy()
        s.inner_b = Mmid <= s.Msys * (1 + 1e-12); s.rmax_b = r.copy(); s.turned = np.zeros(N + 1, bool)
        s.alive_b = np.ones(N + 1, bool); s.Mcapt = 0.0
        s.t = t_of_a(ai)
        # grid
        s.NG = 400; s.re = np.geomspace(0.05 * s.ah, 3.0 * s.xout, s.NG + 1); s.rcg = np.sqrt(s.re[:-1] * s.re[1:])
        s.lrc = np.log(s.rcg)
        s.yprev = np.full(s.NG, 1e-30); s.pg = np.zeros(s.NG); s.Ug = np.zeros(s.NG); s.gsg = np.zeros(s.NG)
        s.rho_g = np.zeros(s.NG)
        if s.key == "P_S2":
            s.eps = s.scale / s.a0; s.Rt, s.y1t, s.y2t = crit_table(s.eps)
        s.nswitch = 0; s.hit_cap = False
    # ---------------- fields on the grid
    def hern(s, r): return s.Mcapt * r * r / (r + s.ah) ** 2
    def update_fields(s):
        a = a_of_t(s.t); rho_s_mean = FS * RHO_M0 / a ** 3; rho_m_mean = RHO_M0 / a ** 3
        oc = np.argsort(s.rc); rcs = s.rc[oc]; Mcc = np.cumsum(s.mc[oc])
        Mce = np.concatenate([[0], Mcc])[np.searchsorted(rcs, s.re)]
        vol = 4 * math.pi / 3 * np.diff(s.re ** 3); rho = np.diff(Mce) / vol
        rho = np.convolve(rho, np.ones(5) / 5, mode="same"); rho[s.rcg > rcs[-1]] = rho_s_mean
        s.rho_g = rho
        rb = s.rb[s.alive_b]; ob = np.argsort(rb); Mbc = np.concatenate([[0], np.cumsum(s.mb[s.alive_b][ob])])
        Mall = Mce[:-1] * 0.5 + Mce[1:] * 0.5 + Mbc[np.searchsorted(rb[ob], s.rcg)] + s.hern(s.rcg)
        gpec = -Gk * (Mall - 4 * math.pi / 3 * rho_m_mean * s.rcg ** 3) / s.rcg ** 2
        rmax = max(rcs[-1], rb.max() if rb.size else 0)
        gpec[s.rcg > rmax] = 0.0; s.gsg = np.sign(gpec); gam_abs = np.abs(gpec)
        key, a0 = s.key, s.a0
        if key in ("NONE", "AKEY"):
            gm = gam_abs / a0; y = 0.5 * (-gm + np.sqrt(gm * gm + 4 * gm)); s.pg = y * a0
            if key == "AKEY":
                s.Ug = (s.vb ** 2 / 2) * S2((gam_abs + s.pg) / s.scale)
            else: s.Ug[:] = 0.0
            return
        if key == "P_LOG":
            Rl = 4 * math.pi * Gk * rho * s.vb ** 2 / a0 ** 2; gm = gam_abs / a0
            # phi(y) = y^2/(1-y) + Rl/(2(1-y)) = gm  ->  y^2 + gm y + Rl/2 - gm = 0
            disc = gm * gm + 4 * (gm - Rl / 2); y = np.where(gm > Rl / 2, 0.5 * (-gm + np.sqrt(np.maximum(disc, 0))), 0.0)
            s.pg = y * a0; s.Ug = -(s.vb ** 2 / 2) * np.log(1 - y); return
        # P_S2 with branch memory
        pb = s.scale; eps = s.eps; R = 4 * math.pi * Gk * rho * s.vb ** 2 / pb ** 2; gm = gam_abs / pb
        def phi(y, Rv): return eps * y * y / (1 - eps * y) + Rv * y / (1 + y * y) ** 2
        lR = np.log10(np.maximum(R, 1e-8)); idx = np.clip(np.round((lR + 8) / 0.01).astype(int), 0, len(s.Rt) - 1)
        y1 = s.y1t[idx]; y2 = s.y2t[idx]; nonmono = np.isfinite(y1) & np.isfinite(y2)
        ymax = (1 / eps) * (1 - 1e-13); ymin = 1e-30
        lo = np.full(s.NG, ymin); hi = np.full(s.NG, ymax)
        y1s = np.where(nonmono, y1, 1.0); y2s = np.where(nonmono, y2, 1.0)
        f1 = phi(y1s, R); f2 = phi(y2s, R)
        lowok = gm <= f1; highok = gm >= f2
        both = nonmono & lowok & highok
        choose_low = np.where(both, s.yprev <= np.sqrt(y1s * y2s), lowok)
        lo = np.where(nonmono & ~choose_low, y2s, lo); hi = np.where(nonmono & choose_low, y1s, hi)
        llo, lhi = np.log(lo), np.log(hi)
        for _ in range(48):
            lm = 0.5 * (llo + lhi); ym = np.exp(lm); fm = phi(ym, R) - gm
            llo = np.where(fm < 0, lm, llo); lhi = np.where(fm < 0, lhi, lm)
        y = np.exp(0.5 * (llo + lhi)); y = np.where(gm <= 0, 0.0, y)
        prev_high = s.yprev > 1; now_high = y > 1
        s.nswitch += int(np.sum(prev_high != now_high))
        s.yprev = np.maximum(y, 1e-30); s.pg = y * pb; s.Ug = (s.vb ** 2 / 2) * S2(y)
    def interp(s, arr, r): return np.interp(np.log(np.maximum(r, s.re[0])), s.lrc, arr)
    # ---------------- accelerations
    def accel(s):
        rb = s.rb[s.alive_b]; rall = np.concatenate([s.rc, rb]); mall = np.concatenate([s.mc, s.mb[s.alive_b]])
        o = np.argsort(rall); cm = np.cumsum(mall[o]) - 0.5 * mall[o]; Menc = np.empty_like(cm); Menc[o] = cm
        Menc = Menc + s.hern(rall)
        Lall = np.concatenate([s.Lc * s.turned_c, (s.Lb * s.turned)[s.alive_b]])
        a = -Gk * Menc * rall / (rall ** 2 + s.ah ** 2) ** 1.5 + OL * H0 ** 2 * rall + Lall ** 2 / rall ** 3   # D2: Plummer softening at a_h
        a += s.interp(s.gsg * s.pg, rall)
        nc = s.rc.size; return a[:nc], a[nc:], rall, Menc, Lall
    def step(s, dt):
        ac, ab, _, _, _ = s.accel()
        s.vc += 0.5 * dt * ac; s.vb_[s.alive_b] += 0.5 * dt * ab
        r_old = s.rc.copy(); s.rc = s.rc + s.vc * dt
        neg = s.rc < 0; s.rc[neg] = -s.rc[neg]; s.vc[neg] = -s.vc[neg]
        al = s.alive_b; s.rb[al] = s.rb[al] + s.vb_[al] * dt; nb = al & (s.rb < 0); s.rb[nb] = -s.rb[nb]; s.vb_[nb] = -s.vb_[nb]
        if s.key not in ("NONE",):
            U_old = s.sign * s.interp(s.Ug, r_old); U_new = s.sign * s.interp(s.Ug, s.rc)
            Ek = 0.5 * s.vc ** 2 + U_old - U_new; refl = Ek < 0
            s.rc[refl] = r_old[refl]; s.vc[refl] = -s.vc[refl]
            ok = ~refl; s.vc[ok] = np.sign(s.vc[ok]) * np.sqrt(2 * Ek[ok])
        if s.sticky: s.stick()
        s.t += dt
        ac, ab, _, _, _ = s.accel()
        s.vc += 0.5 * dt * ac; s.vb_[s.alive_b] += 0.5 * dt * ab
        # baryon capture
        al = s.alive_b; s.rmax_b = np.where(al, np.maximum(s.rmax_b, s.rb), s.rmax_b)
        s.turned |= al & (s.vb_ < 0); s.turned_c |= s.vc < 0
        cap = al & s.inner_b & s.turned & (s.rb < 0.25 * s.rmax_b)
        if cap.any(): s.Mcapt += float(s.mb[cap].sum()); s.alive_b[cap] = False
    def stick(s):
        while True:
            bad = np.nonzero(np.diff(s.rc) < 0)[0]
            if not len(bad): return
            i = bad[0]; m1, m2 = s.mc[i], s.mc[i + 1]; m = m1 + m2
            s.rc[i] = (m1 * s.rc[i] + m2 * s.rc[i + 1]) / m; s.vc[i] = (m1 * s.vc[i] + m2 * s.vc[i + 1]) / m
            s.Lc[i] = (m1 * s.Lc[i] + m2 * s.Lc[i + 1]) / m; s.mc[i] = m
            s.rc = np.delete(s.rc, i + 1); s.vc = np.delete(s.vc, i + 1); s.Lc = np.delete(s.Lc, i + 1); s.mc = np.delete(s.mc, i + 1); s.turned_c[i] |= s.turned_c[i + 1]; s.turned_c = np.delete(s.turned_c, i + 1)
    def dt_now(s):
        ac, ab, rall, Menc, Lall = s.accel()
        v = np.concatenate([s.vc, s.vb_[s.alive_b]]); a = np.abs(np.concatenate([ac, ab])) + 1e-30
        r = np.maximum(rall, 0.1 * s.ah)
        return min(0.03 * float(np.min(r / (np.abs(v) + 1e-30))), 0.03 * float(np.min(np.sqrt(r / a))), 0.005 * s.t)
    def measure(s, R3):
        p3 = float(s.interp(s.pg, np.array([R3]))[0])
        # law's phantom at the same g_N
        a = a_of_t(s.t); rho_m_mean = RHO_M0 / a ** 3
        rall = np.concatenate([s.rc, s.rb[s.alive_b]]); mall = np.concatenate([s.mc, s.mb[s.alive_b]])
        Min = float(mall[rall < R3].sum()) + s.hern(R3)
        gN = Gk * abs(Min - 4 * math.pi / 3 * rho_m_mean * R3 ** 3) / R3 ** 2
        gm = gN / s.a0; plaw = 0.5 * (-gm + math.sqrt(gm * gm + 4 * gm)) * s.a0
        Mc3 = float(s.mc[s.rc < R3].sum()); Mc100 = float(s.mc[s.rc < 100.0].sum())
        Mb3 = float(s.mb[s.alive_b][s.rb[s.alive_b] < R3].sum()) + s.hern(R3)
        Mb100 = float(s.mb[s.alive_b][s.rb[s.alive_b] < 100.0].sum()) + s.hern(100.0)
        # radius enclosing M_sys (Eulerian)
        o = np.argsort(rall); cm = np.cumsum(mall[o]) + s.hern(rall[o]); j = np.searchsorted(cm, s.Msys)
        rsys = float(rall[o][min(j, len(o) - 1)])
        Mcs = float(s.mc[s.rc < rsys].sum()); Mbs = float(s.mb[s.alive_b][s.rb[s.alive_b] < rsys].sum()) + s.hern(rsys)
        phi = Mc3 / (X * s.Mb); nu = p3 / plaw if plaw > 0 else float("nan")
        ph = "LAW PHASE" if (phi <= 0.10 and nu >= 0.5) else ("COLD PHASE" if (phi >= 0.5 and nu <= 0.1) else "MIXED")
        return dict(z=1 / a - 1, phi=phi, nu=nu, phase=ph, Mc_R3=Mc3, Mc_100=Mc100, Mb_R3=Mb3, Mb_100=Mb100, r_sys_kpc=rsys,
                    cold_to_baryon_R3=Mc3 / max(Mb3, 1e-30), cold_to_baryon_100=Mc100 / max(Mb100, 1e-30), cold_to_baryon_rsys=Mcs / max(Mbs, 1e-30),
                    Mcapt=s.Mcapt, U_R3_over_vb2=float(s.interp(s.Ug, np.array([R3]))[0]) / max(s.vb ** 2, 1e-30) if s.vb > 0 else 0.0)
    def run(s, R3, nup=4, tmax=None):
        tz = sorted([(t_of_a(1 / (1 + z)), z) for z in ZSNAP]); snaps = []; k = 0; nstep = 0; T = T0 if tmax is None else tmax
        s.update_fields(); collapse_z = None; sys_idx = int(np.searchsorted(np.concatenate([[0], np.cumsum(s.mc + s.mb)]), s.Msys))
        while s.t < T - 1e-12:
            if nstep % nup == 0: s.update_fields()
            dt = min(s.dt_now(), T - s.t)
            if k < len(tz) and s.t + dt >= tz[k][0]: dt = max(tz[k][0] - s.t, 1e-12)
            s.step(dt); nstep += 1
            if k < len(tz) and s.t >= tz[k][0] - 1e-12:
                s.update_fields(); m = s.measure(R3); m["z"] = tz[k][1]; snaps.append(m); k += 1
            if nstep > 300000: s.hit_cap = True; break
        return snaps, nstep

def jobs():
    """D2: the cut grid (M_b 1e10, 1e11, group, cluster; the primary point and the KA / twin runs also on 1e8, 1e9, 1e12)."""
    J = []; sysm = system_masses(); KEEP = ("g1e10", "g1e11", "group", "cluster"); ALL = tuple(sysm)
    def add(**kw): J.append(dict(id=len(J), **kw))
    for f in FOOTS:
        for nm in ALL:
            Mb, zc = sysm[nm]; add(cls="KA-U0", foot=f, sys=nm, Mb=Mb, zc=zc, key="NONE", vb_x=0.0, pb_div=100)
    for f in FOOTS:
        for nm in ("g1e10", "cluster"):
            Mb, zc = sysm[nm]; add(cls="KA-wall", foot=f, sys=nm, Mb=Mb, zc=zc, key="AKEY", vb_x=10.0, pb_div=100)
        Mb, zc = sysm["g1e10"]; add(cls="T-sign", foot=f, sys="g1e10", Mb=Mb, zc=zc, key="AKEY", vb_x=1.0, pb_div=100, sign=-1.0)
        for nm in ALL:
            Mb, zc = sysm[nm]; add(cls="T-AKEY", foot=f, sys=nm, Mb=Mb, zc=zc, key="AKEY", vb_x=1.0, pb_div=100)
        Mb, zc = sysm["g1e10"]; add(cls="FLUID", foot=f, sys="g1e10", Mb=Mb, zc=zc, key="P_S2", vb_x=1.0, pb_div=100, sticky=True)
    for pbd in (100, 1000, 10, 1):
        for vx in (1.0, 1.5, 2.0):
            for f in FOOTS:
                for nm in (ALL if (pbd == 100 and vx == 1.0) else KEEP):
                    Mb, zc = sysm[nm]; add(cls="GRID", foot=f, sys=nm, Mb=Mb, zc=zc, key="P_S2", vb_x=vx, pb_div=pbd)
    for vx in (1.0, 1.5, 2.0):
        for f in FOOTS:
            for nm in KEEP:
                Mb, zc = sysm[nm]; add(cls="GRID", foot=f, sys=nm, Mb=Mb, zc=zc, key="P_LOG", vb_x=vx, pb_div=1)
    return J

def do_job(j):
    t0 = time.time(); R3si, rtasi = radii_si(j["foot"], j["Mb"]); R3 = R3si / KPCM
    r = Run(j); snaps, ns = r.run(R3)
    last = snaps[-1]; ph = last["phase"]; zset = ZSNAP[0]
    for m in snaps:
        pass
    for i in range(len(snaps) - 1, -1, -1):
        if snaps[i]["phase"] != ph: zset = snaps[i + 1]["z"] if i + 1 < len(snaps) else 0.0; break
    else: zset = snaps[0]["z"]
    return dict(job=j, R3_kpc=R3, rta_kpc=rtasi / KPCM, di_sys=r.di_sys, cap_bites_at_sys=r.cap_bites_at_sys, final=last, snaps=snaps,
                set_at_z=zset, steps=ns, hit_step_cap=r.hit_cap, z_end=snaps[-1]["z"] if snaps else None, branch_switches=r.nswitch, seconds=round(time.time() - t0, 1))

def ka():
    out = {}
    # KA-E: test shell, point mass + step U at r_s; energy across the step (static potential)
    M = 1e10; rs = 50.0; Ustep = 0.5 * (VSTAR["canonical"]) ** 2
    def U(r): return Ustep * (r < rs)
    Lt = math.sqrt(2 * Gk * M * 10.0)                           # angular momentum: pericentre of order 10 kpc, inside the step
    def run_shell(E0):
        phi = lambda r: -Gk * M / r + Lt ** 2 / (2 * r * r)
        r = 200.0; v = -math.sqrt(max(2 * (E0 - phi(r) - U(r)), 0)); dt = 2e-6; Es = []; inside = False
        for _ in range(2000000):
            a = -Gk * M / r ** 2 + Lt ** 2 / r ** 3; v += 0.5 * dt * a; r_old = r; r = r + v * dt
            Ek = 0.5 * v * v + U(r_old) - U(r)
            if Ek < 0: r = r_old; v = -v
            else: v = math.copysign(math.sqrt(2 * Ek), v)
            a = -Gk * M / r ** 2 + Lt ** 2 / r ** 3; v += 0.5 * dt * a
            inside |= r < rs; Es.append(0.5 * v * v + phi(r) + U(r))
            if v > 0 and r > 150: break
        Es = np.array(Es); return float(np.max(np.abs(Es / Es[0] - 1))), inside
    phis = -Gk * M / rs
    eA, inA = run_shell(phis + 2 * Ustep); eB, inB = run_shell(phis + 0.5 * Ustep)
    out["KA_E"] = dict(above=dict(max_rel_dE=eA, entered=inA), below=dict(max_rel_dE=eB, entered=inB),
                       pass_=bool(eA <= 1e-6 and inA and (not inB) and eB <= 1e-6))
    # KA-node: R_3 against FMC1's radii() (exec'd from fmc1.py's source would run it; compare against the npz directly as FMC1 reads it)
    lg = 10.0; p = node("canonical", lg); rr = math.sqrt(G * 1e10 * MS / A0SI["canonical"]); R3a = p["xset"] * rr if int(round(p["mode"])) else 0.535 * p["xf"] * rr
    R3b, _ = radii_si("canonical", 1e10); out["KA_node"] = dict(R3_kpc=R3b / KPCM, rel=abs(R3a / R3b - 1), pass_=abs(R3a / R3b - 1) <= 1e-12)
    out["systems"] = {k: dict(Mb=v[0], zc=v[1]) for k, v in system_masses().items()}
    out["vstar_kms"] = {f: VSTAR[f] / KMS for f in FOOTS}
    json.dump(out, open(os.path.join(WORK, "p4_ka.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))

def grade():
    rows = []
    for fn in sorted(os.listdir(WORK)):
        if fn.startswith("p4_parts_") and fn.endswith(".jsonl"):
            rows += [json.loads(l) for l in open(os.path.join(WORK, fn)) if l.strip()]
    kaj = json.load(open(os.path.join(WORK, "p4_ka.json")))
    byid = {r["job"]["id"]: r for r in rows}
    OUT = []; Pp = lambda s="": (OUT.append(s), print(s))
    Pp("FMC5 Part 4 (POST HOC, information only): hysteresis in a spherical model. Adopts nothing.")
    Pp(f"KA-E: {kaj['KA_E']}"); Pp(f"KA-node: {kaj['KA_node']}"); Pp(f"systems: {kaj['systems']}")
    res = dict(ka=kaj, runs=rows)
    def sel(**kw): return [r for r in rows if all(r["job"].get(k) == v for k, v in kw.items())]
    ok = dict(KA_E=kaj["KA_E"]["pass_"], KA_node=kaj["KA_node"]["pass_"])
    u0 = sel(cls="KA-U0"); ok["KA_U0"] = bool(u0) and all(r["final"]["phi"] >= 0.5 for r in u0)
    Pp("\nKA-U0 (no key, law on): " + "; ".join(f"{r['job']['foot'][:3]} {r['job']['sys']}: phi {r['final']['phi']:.2f}, cold/baryon R3 {r['final']['cold_to_baryon_R3']:.2f}, 100kpc {r['final']['cold_to_baryon_100']:.2f}, r_sys {r['final']['cold_to_baryon_rsys']:.2f} (5.41)" for r in u0) + f" -> {'PASS' if ok['KA_U0'] else 'FAIL'}")
    kw = sel(cls="KA-wall"); ok["KA_wall"] = bool(kw) and all(r["final"]["phi"] <= 0.05 for r in kw)
    Pp("KA-wall (|A| key, 10 v*): " + "; ".join(f"{r['job']['foot'][:3]} {r['job']['sys']} phi {r['final']['phi']:.3f}" for r in kw) + f" -> {'PASS' if ok['KA_wall'] else 'FAIL'}")
    ts = sel(cls="T-sign"); ok["T_sign"] = True
    for r in ts:
        ref = [u for u in u0 if u["job"]["foot"] == r["job"]["foot"] and u["job"]["sys"] == "g1e10"][0]
        b = r["final"]["Mc_R3"] > ref["final"]["Mc_R3"]; ok["T_sign"] &= b
        Pp(f"T-sign [{r['job']['foot']}]: cold mass in R3 {r['final']['Mc_R3']:.3g} vs U=0 {ref['final']['Mc_R3']:.3g} -> {'BITES' if b else 'DOES NOT BITE'}")
    ta = sel(cls="T-AKEY"); ok["T_AKEY"] = bool(ta)
    for r in ta:
        want_empty = r["job"]["sys"].startswith("g1e"); b = (r["final"]["phi"] <= 0.10) if want_empty else (r["final"]["phi"] >= 0.5); ok["T_AKEY"] &= b
    Pp("T-AKEY (|A| key at v*, a0/100; FMC1: galaxies none, group and cluster retain): " + "; ".join(f"{r['job']['foot'][:3]} {r['job']['sys']} phi {r['final']['phi']:.3f}" for r in ta) + f" -> {'REPRODUCES' if ok['T_AKEY'] else 'DOES NOT REPRODUCE'}")
    allok = all(ok.values()); res["checks"] = ok
    Pp(f"checks: {ok} -> {'all pass' if allok else 'a check failed: Part 4 words are NO VERDICT (would-be words printed)'}")
    fl = sel(cls="FLUID")
    for r in fl:
        ref = [g for g in sel(cls="GRID", key="P_S2", vb_x=1.0, pb_div=100, sys="g1e10") if g["job"]["foot"] == r["job"]["foot"]]
        Pp(f"FLUID repeat [{r['job']['foot']}] 1e10 (v*, a0/100): sticky phi {r['final']['phi']:.3f} {r['final']['phase']} vs shells " + (f"{ref[0]['final']['phi']:.3f} {ref[0]['final']['phase']}" if ref else "n/a"))
    # sorting table
    words = {}
    Pp("\nSorting table (phase at z = 0, set at z; phi = M_cold(<R3)/(5.41 M_b), nu = p/p_law at R3):")
    for f in FOOTS:
        words[f] = {}
        for key, pbs in (("P_S2", (1000, 100, 10, 1)), ("P_LOG", (1,))):
            for pbd in pbs:
                for vx in (1.0, 1.5, 2.0):
                    g = [r for r in sel(cls="GRID", key=key, vb_x=vx, pb_div=pbd) if r["job"]["foot"] == f]
                    if not g: continue
                    ph = {r["job"]["sys"]: r["final"]["phase"] for r in g}
                    gals = [ph.get(k) for k in ("g1e8", "g1e9", "g1e10", "g1e11", "g1e12")]
                    complete = len(g) == 7; reduced = (len(g) == 4)
                    gals = [x for x in gals if x is not None]
                    right = (complete or reduced) and len(gals) >= 2 and all(x == "LAW PHASE" for x in gals) and ph.get("cluster") == "COLD PHASE" and ph.get("group") in ("MIXED", "COLD PHASE")
                    wrong = []
                    if not all(x == "LAW PHASE" for x in gals): wrong.append("galaxies")
                    if ph.get("group") not in ("MIXED", "COLD PHASE"): wrong.append("group")
                    if ph.get("cluster") != "COLD PHASE": wrong.append("cluster")
                    lab = f"{key}|p_b=a0/{pbd}|v_b={vx}v*"
                    words[f][lab] = "RIGHT PHASES" if right else ("WRONG PHASES (" + ", ".join(wrong) + ")" + ("" if complete else (" [reduced: galaxies 1e10, 1e11 only]" if reduced else " [incomplete]")))
                    if right and reduced: words[f][lab] = "RIGHT PHASES [reduced: galaxies 1e10, 1e11 only]"
                    Pp(f"  [{f}] {lab}: " + "; ".join(f"{r['job']['sys']} {r['final']['phase']} (phi {r['final']['phi']:.2f}, nu {r['final']['nu']:.2f}, Mc100 {r['final']['Mc_100']:.2e}, set z {r['set_at_z']})" for r in sorted(g, key=lambda r: r['job']['Mb'])) + f" -> {words[f][lab]}")
    res["words"] = words if allok else {"NO VERDICT": True, "would_be": words}
    res["record_content"] = dict(galaxies="none (f <= 0.33 / 0.19 in discs; nothing bound at 100-300 kpc)", groups="partial, f 0.9-3.5 (fragile)", clusters="most, f 4.2 / 3.8")
    json.dump(res, open(os.path.join(HERE, "fmc5_p4.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "fmc5_p4.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "ka": ka()
    elif mode == "grade": grade()
    elif mode == "one":
        j = jobs()[int(sys.argv[2])]; r = do_job(j)
        print(json.dumps({k: v for k, v in r.items() if k != "snaps"}, default=float, indent=1))
        for m in r["snaps"]: print(f"  z {m['z']}: phase {m['phase']} phi {m['phi']:.3f} nu {m['nu']:.3f} Mc100 {m['Mc_100']:.3g} Mcapt {m['Mcapt']:.3g} c/b R3 {m['cold_to_baryon_R3']:.2f} U/vb2 {m['U_R3_over_vb2']:.3f}")
    elif mode == "run":
        sh, n = int(sys.argv[2]), int(sys.argv[3]); J = jobs()
        only = sys.argv[4] if len(sys.argv) > 4 else None
        fn = os.path.join(WORK, f"p4_parts_{sh}.jsonl"); done = set()
        if os.path.exists(fn): done = {json.loads(l)["job"]["id"] for l in open(fn) if l.strip()}
        for j in J:
            if j["id"] % n != sh or j["id"] in done: continue
            if j["cls"] == "GRID" and ((j["key"] == "P_S2" and j["pb_div"] in (10, 1)) or (j["key"] == "P_LOG" and j["vb_x"] != 1.0)): continue   # D4
            if j["cls"] == "GRID" and j["key"] == "P_S2" and j["vb_x"] != 1.0: continue   # D5
            if j["cls"] == "T-AKEY" and j["sys"] in (("g1e11", "g1e12") if j["foot"] == "canonical" else ("g1e8", "g1e9", "g1e11", "g1e12")): continue   # D5
            if only and j["cls"] != only and not (only == "GRID100" and j["cls"] == "GRID" and j["pb_div"] == 100 and j["key"] == "P_S2"): continue
            r = do_job(j); open(fn, "a").write(json.dumps(r, default=float) + "\n")
            print(j["id"], j["cls"], j["foot"], j["sys"], j["key"], j["vb_x"], j["pb_div"], r["final"]["phase"], round(r["final"]["phi"], 3), r["seconds"], "s", flush=True)
