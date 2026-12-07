"""RCZ1: does RC100 read with constant a0 (p = 0) or a0 proportional to E(z) (p = 1)?

Run:  python3 -I -B rcz1.py forecast   (reads inputs.csv only; writes forecast.out)
      python3 -I -B rcz1.py score      (reads inputs.csv + outcome.csv once; writes score.out, rcz1.json; refuses a 2nd run)
      python3 -I -B rcz1.py mutate     (control twin: plants p = 1 into the outcome; writes rcz1_MUTATE.out / .json)
Criteria: FROZEN_CRITERIA.md (6676184153). Data: Nestor Shachar et al. 2023, ApJ 944, 78, Table B1.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import csv, json, math, os, sys
import numpy as np
from scipy.special import i0, i1, k0, k1

HERE = os.path.dirname(os.path.abspath(__file__))
G = 6.67430e-11; MSUN = 1.98892e30; KPC = 3.085678e19; C = 2.99792458e8
OL = 0.6847; OM = 1.0 - OL; H0 = 67.4e3 / (1e3 * KPC)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A_BUL = 1.0 / 1.8153  # kpc, Hernquist a for projected R_e,bulge = 1 kpc
ZCUT = 1.5; NMC = 2000; NBOOT = 5000; NMOCK = 200
SYS_ABS = 0.15; SYS_DIFF = 0.10; SIG_OBS_FORECAST = 0.10
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); OUT.append(s)


def read(name):
    rows = list(csv.reader(open(os.path.join(HERE, name))))
    hdr = rows[1]; body = rows[2:]
    return {h: [r[i] for r in body] for i, h in enumerate(hdr)}


def E(z):
    return np.sqrt(OM * (1 + z) ** 3 + OL)


def nu_rar(y):
    return 1.0 / (-np.expm1(-np.sqrt(y)))


def nu_p2(y):
    return np.sqrt(1.0 + 1.0 / y)


def g_bar(lMb, lMbul, Re, geom="thin"):
    Mb = 10.0 ** lMb; Mbul = np.minimum(10.0 ** lMbul, Mb); Md = Mb - Mbul
    R = Re * KPC; a = A_BUL * KPC
    if geom == "thin":
        Rd = R / 1.678; u = R / (2 * Rd)
        S0 = Md * MSUN / (2 * np.pi * Rd ** 2)
        vd2 = 4 * np.pi * G * S0 * Rd * u ** 2 * (i0(u) * k0(u) - i1(u) * k1(u))
        return vd2 / R + G * Mbul * MSUN / (R + a) ** 2
    return G * (0.5 * Md + Mbul * (R / (R + a)) ** 2) * MSUN / R ** 2


def fpred(gb, a0z, nu=nu_rar):
    return 1.0 - 1.0 / nu(gb / a0z)


class Data:
    def __init__(self):
        d = read("inputs.csv")
        self.id = d["id"]; self.z = np.array(d["z"], float)
        self.lMb = np.array(d["logMbar"], float); self.lMbe = np.array(d["logMbar_err"], float)
        self.lMbul = np.array(d["logMbul"], float); self.lMbule = np.array(d["logMbul_err"], float)
        self.Re = np.array(d["Re_kpc"], float); self.Ree = np.array(d["Re_err_kpc"], float)
        self.n = len(self.z); self.hi = self.z >= ZCUT
        rng = np.random.default_rng(20261207)
        self.mc = (self.lMb[None] + self.lMbe[None] * rng.standard_normal((NMC, self.n)),
                   self.lMbul[None] + self.lMbule[None] * rng.standard_normal((NMC, self.n)),
                   np.maximum(self.Re[None] + self.Ree[None] * rng.standard_normal((NMC, self.n)), 0.1))

    def a0z(self, foot, p, z=None):
        z = self.z if z is None else z
        return A0[foot] * E(z) ** p

    def fp(self, foot, p, dlog=0.0, geom="thin", nu=nu_rar, z=None, a0z=None):
        gb = g_bar(self.lMb + dlog, self.lMbul + dlog, self.Re, geom)
        return fpred(gb, self.a0z(foot, p, z) if a0z is None else a0z, nu)

    def sig_pred(self, foot, p, z=None):
        gb = g_bar(*self.mc)
        return np.std(fpred(gb, self.a0z(foot, p, z)[None]), axis=0)


def wmean(x, w):
    return np.sum(w * x, axis=-1) / np.sum(w, axis=-1)


def stats(res, w, hi):
    Dabs = wmean(res, w)
    h = hi.astype(float); lo = 1.0 - h  # masks multiply (a 2-D boolean index would pool bootstrap rows)
    Dd = np.sum(w * res * h, -1) / np.sum(w * h, -1) - np.sum(w * res * lo, -1) / np.sum(w * lo, -1)
    return Dabs, Dd


def boot_sig(res, w, hi, seed):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(res), (NBOOT, len(res)))
    a, d = stats(res[idx], w[idx], hi[idx])
    return float(np.std(a)), float(np.std(d))


def sys_sig(D, foot, p, f_obs, w):
    fa = [D.fp(foot, p, dlog=s) for s in (+SYS_ABS, -SYS_ABS)]
    sa = abs(stats(f_obs - fa[0], w, D.hi)[0] - stats(f_obs - fa[1], w, D.hi)[0]) / 2
    fd = []
    for s in (+SYS_DIFF, -SYS_DIFF):
        dl = np.where(D.hi, s, 0.0)
        fd.append(D.fp(foot, p, dlog=dl))
    sd = abs(stats(f_obs - fd[0], w, D.hi)[1] - stats(f_obs - fd[1], w, D.hi)[1]) / 2
    return float(sa), float(sd)


def forecast(D, quiet=False):
    res = {}
    for foot in A0:
        f0, f1 = D.fp(foot, 0), D.fp(foot, 1)
        sp0 = D.sig_pred(foot, 0)
        w = 1.0 / (SIG_OBS_FORECAST ** 2 + sp0 ** 2)
        Dp_abs, Dp_diff = stats(f1 - f0, w, D.hi)
        ss_abs = math.sqrt(1 / w.sum()); ss_diff = math.sqrt(1 / w[D.hi].sum() + 1 / w[~D.hi].sum())
        sy_abs, sy_diff = sys_sig(D, foot, 0, f1, w)
        r = {}
        for k, Dp, ss, sy in (("D_abs", Dp_abs, ss_abs, sy_abs), ("D_diff", Dp_diff, ss_diff, sy_diff)):
            S = abs(Dp) / math.hypot(ss, sy); S15 = abs(Dp) / math.hypot(1.5 * ss, sy)
            r[k] = dict(D_pred=float(Dp), sigma_stat=ss, sigma_sys=sy, S=S, S_stat_x1p5=S15, powered=S >= 2)
        r["mean_f_pred_p0"] = float(f0.mean()); r["mean_f_pred_p1"] = float(f1.mean())
        res[foot] = r
        if not quiet:
            P(f"\n[{foot}] a0 = {A0[foot]:.4e}; mean f_pred p=0 {f0.mean():.3f}, p=1 {f1.mean():.3f}; "
              f"N = {D.n} (z >= {ZCUT}: {int(D.hi.sum())})")
            for k in ("D_abs", "D_diff"):
                x = r[k]
                P(f"  {k}: D_pred(p=1) - D_pred(p=0) = {x['D_pred']:+.4f}; sigma_stat {x['sigma_stat']:.4f}, "
                  f"sigma_sys {x['sigma_sys']:.4f} -> S = {x['S']:.2f} ({'POWERED' if x['powered'] else 'NO POWER'}); "
                  f"S with sigma_stat x1.5 = {x['S_stat_x1p5']:.2f} (information)")
    return res


def word(z0, z1):
    if abs(z0) < 2 and abs(z1) >= 2:
        return "CONSTANT a0 STANDS, HUBBLE-TIED DOES NOT"
    if abs(z0) >= 2:
        return "CONSTANT a0 FAILS ON THIS FOOTING (" + ("|z_1| < 2" if abs(z1) < 2 else "|z_1| >= 2 too") + ")"
    return "NOT SEPARATED"


def read_full(D, f_obs, s_obs, foot, seed, z=None):
    """D(p), sigma_boot, sigma_sys, sigma_tot, z for p = 0, 1 (z: optional shuffled redshifts)."""
    out = {}
    hi = D.hi if z is None else (z >= ZCUT)
    for p in (0, 1):
        f = D.fp(foot, p, z=z); w = 1.0 / (s_obs ** 2 + D.sig_pred(foot, p, z=z) ** 2)
        Da, Dd = stats(f_obs - f, w, hi)
        ba, bd = boot_sig(f_obs - f, w, hi, seed + p)
        if z is None:
            sa, sd = sys_sig(D, foot, p, f_obs, w)
        else:
            sa = sd = 0.0
        ta, td = math.hypot(ba, sa), math.hypot(bd, sd)
        out[p] = dict(D_abs=float(Da), sb_abs=ba, ss_abs=sa, st_abs=ta, z_abs=float(Da / ta),
                      D_diff=float(Dd), sb_diff=bd, ss_diff=sd, st_diff=td, z_diff=float(Dd / td))
    return out


def controls(D, s_obs, foot, fc):
    rng = np.random.default_rng(777)
    res = {}
    zs = {}
    for planted in (0, 1):
        f_true = D.fp(foot, planted)
        za = {0: [], 1: []}; zd = {0: [], 1: []}; zsh = []
        for m in range(NMOCK):
            fo = f_true + s_obs * rng.standard_normal(D.n)
            r = read_full_fast(D, fo, s_obs, foot, fc, 1000 + m)
            for p in (0, 1):
                za[p].append(r[p]["z_abs"]); zd[p].append(r[p]["z_diff"])
            if planted == 1:
                zp = rng.permutation(D.z)
                hi = zp >= ZCUT
                f0 = D.fp(foot, 0); w = 1.0 / (s_obs ** 2 + fc["sp"][0] ** 2)
                Dd = stats(fo - f0, w, hi)[1]
                bd = boot_sig(fo - f0, w, hi, 5000 + m)[1]
                zsh.append(Dd / math.hypot(bd, fc["ssd"][0]))
        res[planted] = {k: dict(med_abs_z0=float(np.median(np.abs(za[0]))) if k == "D_abs" else float(np.median(np.abs(zd[0]))),
                                med_abs_z1=float(np.median(np.abs(za[1]))) if k == "D_abs" else float(np.median(np.abs(zd[1]))))
                        for k in ("D_abs", "D_diff")}
        if planted == 1:
            res["C3_med_abs_z_diff0_shuffled"] = float(np.median(np.abs(zsh)))
    out = {}
    for k in ("D_abs", "D_diff"):
        c1 = res[0][k]["med_abs_z0"] < 2 and res[0][k]["med_abs_z1"] >= 2
        c2 = res[1][k]["med_abs_z1"] < 2 and res[1][k]["med_abs_z0"] >= 2
        out[k] = dict(C1=res[0][k], C1_pass=c1, C2=res[1][k], C2_pass=c2)
    out["C3_med_abs_z_diff0_shuffled"] = res["C3_med_abs_z_diff0_shuffled"]
    out["C3_pass"] = res["C3_med_abs_z_diff0_shuffled"] < 1
    return out


def read_full_fast(D, f_obs, s_obs, foot, fc, seed):
    """as read_full, with sigma_pred and sigma_sys taken from the real-data read (mocks carry no systematic offset)."""
    out = {}
    for p in (0, 1):
        f = fc["f"][p]; w = 1.0 / (s_obs ** 2 + fc["sp"][p] ** 2)
        Da, Dd = stats(f_obs - f, w, D.hi)
        ba, bd = boot_sig(f_obs - f, w, D.hi, seed * 2 + p)
        out[p] = dict(z_abs=float(Da / math.hypot(ba, fc["ssa"][p])), z_diff=float(Dd / math.hypot(bd, fc["ssd"][p])))
    return out


def info_rows(D, f_obs, s_obs, Vc, s0, foot, seed):
    rows = {}
    if foot == "canonical":
        for name, div in (("cH(z)/6", 6.0), ("cH(z)/(2 pi)", 2 * math.pi)):
            a0z = C * H0 * E(D.z) / div
            f = D.fp(foot, 0, a0z=a0z)
            w = 1.0 / (s_obs ** 2 + D.sig_pred(foot, 0) ** 2)  # sigma_pred at the footing's constant a0 (approximation, info)
            Da, Dd = stats(f_obs - f, w, D.hi); ba, bd = boot_sig(f_obs - f, w, D.hi, seed)
            rows[name] = dict(a0_z0=C * H0 / div, D_abs=float(Da), z_abs=float(Da / ba), D_diff=float(Dd), z_diff=float(Dd / bd),
                              note="bootstrap sigma only")
    keep = Vc / s0 >= 3
    sub = {}
    for p in (0, 1):
        f = D.fp(foot, p); w = 1.0 / (s_obs ** 2 + D.sig_pred(foot, p) ** 2)
        Da, Dd = stats((f_obs - f)[keep], w[keep], D.hi[keep])
        ba, bd = boot_sig((f_obs - f)[keep], w[keep], D.hi[keep], seed + 10 + p)
        sub[p] = dict(D_abs=float(Da), z_abs=float(Da / ba), D_diff=float(Dd), z_diff=float(Dd / bd))
    rows["Vcirc/sigma0 >= 3 only"] = dict(N=int(keep.sum()), dropped=int((~keep).sum()), p=sub, note="bootstrap sigma only")
    for name, kw in (("spherical geometry", dict(geom="sph")), ("P2 kernel sqrt(1+1/y)", dict(nu=nu_p2))):
        sub = {}
        for p in (0, 1):
            f = D.fp(foot, p, **kw); w = 1.0 / (s_obs ** 2 + D.sig_pred(foot, p) ** 2)
            Da, Dd = stats(f_obs - f, w, D.hi); ba, bd = boot_sig(f_obs - f, w, D.hi, seed + 20 + p)
            sub[p] = dict(mean_f_pred=float(f.mean()), D_abs=float(Da), z_abs=float(Da / ba), D_diff=float(Dd), z_diff=float(Dd / bd))
        rows[name] = dict(p=sub, note="bootstrap sigma only")
    rng = np.random.default_rng(31337)
    f0 = D.fp(foot, 0); w = 1.0 / (s_obs ** 2 + D.sig_pred(foot, 0) ** 2)
    dd = [stats(f_obs - f0, w, rng.permutation(D.z) >= ZCUT)[1] for _ in range(NMOCK)]
    rows["real data, z shuffled: D_diff(0)"] = dict(median=float(np.median(dd)), p16=float(np.percentile(dd, 16)),
                                                     p84=float(np.percentile(dd, 84)))
    return rows


def score(mutate=False):
    tag = "_MUTATE" if mutate else ""
    lock = os.path.join(HERE, "rcz1" + tag + ".json")
    if os.path.exists(lock):
        sys.exit("score already run (" + os.path.basename(lock) + " exists); refusing a second read")
    D = Data()
    o = read("outcome.csv")
    assert o["id"] == D.id
    f_obs = np.array(o["fDM_Re"], float); s_obs = np.maximum(np.array(o["fDM_Re_err"], float), 0.01)
    Vc = np.array(o["Vcirc_Re_kms"], float); s0 = np.array(o["sigma0_kms"], float)
    P("RCZ1 score" + (" MUTATE (outcome replaced by f_pred(p=1) on the canonical footing + noise)" if mutate else ""))
    P(f"N = {D.n} galaxies, z {D.z.min():.2f}-{D.z.max():.2f}, z >= {ZCUT}: {int(D.hi.sum())}; dropped 0")
    if mutate:
        f_obs = D.fp("canonical", 1) + s_obs * np.random.default_rng(99).standard_normal(D.n)
    fcast = forecast(D, quiet=True)
    J = dict(N=D.n, N_hi=int(D.hi.sum()), forecast=fcast, footings={})
    for foot in A0:
        P(f"\n===== [{foot}] a0 = {A0[foot]:.4e} m/s^2 =====")
        r = read_full(D, f_obs, s_obs, foot, 42)
        fc = dict(f={p: D.fp(foot, p) for p in (0, 1)}, sp={p: D.sig_pred(foot, p) for p in (0, 1)},
                  ssa={p: r[p]["ss_abs"] for p in (0, 1)}, ssd={p: r[p]["ss_diff"] for p in (0, 1)})
        ctl = controls(D, s_obs, foot, fc)
        words = {}
        for k, kk in (("D_abs", "abs"), ("D_diff", "diff")):
            S = fcast[foot][k]["S"]; z0 = r[0]["z_" + kk]; z1 = r[1]["z_" + kk]
            for p in (0, 1):
                P(f"  {k} p={p}: D = {r[p][k]:+.4f}  sigma_boot {r[p]['sb_' + kk]:.4f}  sigma_sys {r[p]['ss_' + kk]:.4f}  "
                  f"sigma_tot {r[p]['st_' + kk]:.4f}  z = {r[p]['z_' + kk]:+.2f}")
            c = ctl[k]
            P(f"    forecast S = {S:.2f}; C1 (p=0 planted) median |z0| {c['C1']['med_abs_z0']:.2f}, |z1| {c['C1']['med_abs_z1']:.2f} "
              f"-> {'pass' if c['C1_pass'] else 'FAIL'}; C2 (p=1 planted) median |z1| {c['C2']['med_abs_z1']:.2f}, "
              f"|z0| {c['C2']['med_abs_z0']:.2f} -> {'pass' if c['C2_pass'] else 'FAIL'}")
            if S < 2:
                w_ = "NO POWER (INFORMATION ONLY: " + word(z0, z1) + ")"
            elif not (c["C1_pass"] and c["C2_pass"] and (k == "D_abs" or ctl["C3_pass"])):
                w_ = "NOT EVALUABLE (control failed)"
            else:
                w_ = word(z0, z1)
            words[k] = w_
            P(f"    WORD {k}: {w_}")
        P(f"  C3 shuffle (p=1 planted, z shuffled): median |z of D_diff(0)| = {ctl['C3_med_abs_z_diff0_shuffled']:.2f} -> "
          f"{'pass' if ctl['C3_pass'] else 'FAIL'}")
        given = [w for w in words.values() if not w.startswith("NO POWER")]
        if not given:
            line = "NO POWER"
        elif len(given) == 1 or given[0] == given[1]:
            line = given[0]
        else:
            line = "MIXED (D_abs: " + words["D_abs"] + " / D_diff: " + words["D_diff"] + ")"
        P(f"  FOOTING LINE [{foot}]: {line}")
        info = info_rows(D, f_obs, s_obs, Vc, s0, foot, 900)
        P("  information rows (no words):")
        for name, v in info.items():
            P("    " + name + ": " + json.dumps(v, default=float))
        J["footings"][foot] = dict(read=r, controls=ctl, words=words, line=line, info=info)
    with open(lock, "w") as fh:
        json.dump(J, fh, indent=1, default=float)
    OUT.append("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    open(os.path.join(HERE, "score" + tag + ".out" if not mutate else "rcz1_MUTATE.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "forecast":
        D = Data()
        P("RCZ1 forecast from inputs.csv only (sigma_obs assumed 0.10 for every galaxy; judgement value)")
        P(f"N = {D.n}, z {D.z.min():.2f}-{D.z.max():.2f}, z >= {ZCUT}: {int(D.hi.sum())}")
        r = forecast(D)
        json.dump(r, open(os.path.join(HERE, "forecast.json"), "w"), indent=1, default=float)
        OUT.append("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
        open(os.path.join(HERE, "forecast.out"), "w").write("\n".join(OUT) + "\n")
    elif cmd == "score":
        score()
    elif cmd == "mutate":
        score(mutate=True)
    else:
        sys.exit(__doc__)
