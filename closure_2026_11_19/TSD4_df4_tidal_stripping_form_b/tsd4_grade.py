#!/usr/bin/env python3
"""TSD4 grade (criteria TIDAL_CRITERIA.md section 4/5): reads runs/*.json -> tsd4_grade.out, tsd4_grade.json.
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import json, math, os, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
G = 4.30091e-6; REV = 1.30477
A0 = {"canonical": 9.3603e-11 * 3.0857e13, "alt": 1.1312e-10 * 3.0857e13}
def gl(gN, a0): y = gN / a0; return a0 * (0.5 * y + np.sqrt(0.25 * y * y + y))
def sig_an(Ms, Re, a0, newton=False):
    r12 = 4 / 3 * Re; gN = G * 0.5 * Ms / r12 ** 2; g = gN if newton else gl(gN, a0)
    return math.sqrt(r12 * g / 3)
SIG = {"fiducial": (6.3, 2.5, 1.6), "KCWI_stars": (8.0, 2.3, 1.9), "GC7": (4.2, 4.4, 2.2)}
def resid(s, ep, em, sp):
    R = 2 * math.log10(s / sp); e = ep if s < sp else em; return R, 2 * e / s / math.log(10)
OUT = []
def P(s=""): print(s); OUT.append(str(s))
R = {}
iso = json.load(open(os.path.join(HERE, "runs", "iso.json")))
niso = json.load(open(os.path.join(HERE, "runs", "newton_iso.json")))
a0c = A0["canonical"]
si = np.array([s["sig"] for s in iso["snaps"]]); sn = np.array([s["sig"] for s in niso["snaps"]])
cal = 2 * math.log10(si.mean() / sig_an(1.5e8, 1.6, a0c))
P(f"KA2 isolated B: N-body sigma mean {si.mean():.2f} (first {si[0]:.2f}, last {si[-1]:.2f}, drift {abs(si[-5:].mean()/si[:5].mean()-1)*100:.1f} %), "
  f"analytic {sig_an(1.5e8,1.6,a0c):.2f}: calibration {cal:+.3f} dex -> {'PASS' if abs(si[-5:].mean()/si[:5].mean()-1)<0.05 and abs(si.mean()/sig_an(1.5e8,1.6,a0c)-1)<0.10 else 'FAIL'}")
P(f"KA3 Newton-only: N-body sigma mean {sn.mean():.2f}, analytic {sig_an(1.5e8,1.6,a0c,True):.2f} -> {'PASS' if abs(sn.mean()/sig_an(1.5e8,1.6,a0c,True)-1)<0.10 else 'FAIL'}")
R["KA2"] = dict(sig_nb=float(si.mean()), cal=cal); R["KA3"] = dict(sig_nb=float(sn.mean()))
P(f"Isolated cold component: total {iso['Mdust']:.2e} Msun, inside r_1/2 {iso['Mdust_in_r12']:.2e} (stars inside r_1/2 7.5e7)")
P("\nPer run (host NGC 1035 under form B; best post-pericentre snapshot with f* >= 0.5 and R_e in 1.2-2.2 kpc; and the final snapshot)")
P("S = 2 log10(sigma_nb / sigma_B,iso(remnant M*, R_e)) - calibration; R_tidal = R_B(DF4) - S; + = toward the law")
for fn in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
    nm = os.path.basename(fn)[:-5]
    if nm in ("iso", "newton_iso"): continue
    d = json.load(open(fn)); cfg = d["cfg"]; a0 = A0[cfg["foot"]]; sn_ = d["snaps"]
    dd = np.array([s["d"] for s in sn_]); t = np.array([s["t_gyr"] for s in sn_])
    peri = [i for i in range(1, len(dd) - 1) if dd[i] < dd[i - 1] and dd[i] <= dd[i + 1]]
    i0 = peri[0] if peri else len(dd)
    sigB_obs = sig_an(1.5e8, 1.6, a0)
    rows = []
    for i, s in enumerate(sn_):
        if i < i0 or not np.isfinite(s.get("sig", np.nan)): continue
        S = 2 * math.log10(s["sig"] / sig_an(s["Mstar_bound"], s["Re"], a0)) - cal
        ok = s["f_star"] >= 0.5 and 1.2 <= s["Re"] <= 2.2
        rows.append(dict(i=i, t=s["t_gyr"], S=S, ok=ok, **{k: s[k] for k in ("f_star", "f_dust", "Re", "sig", "Mdust_in_r12")}))
    best = min([r for r in rows if r["ok"]], key=lambda r: r["S"], default=None)
    anyb = min(rows, key=lambda r: r["S"], default=None)
    fin = rows[-1] if rows else None
    out = dict(cfg=cfg, v_at_21_5=d.get("v_at_21.5kpc"), peri_t=[float(t[i]) for i in peri], peri_d=[float(dd[i]) for i in peri], best_ok=best, best_any=anyb, final=fin, words={})
    P(f"\n{nm}: Mbh {cfg['Mbh']:.1e}, rp {cfg['rp']}, ra {cfg['ra']}, r_t {cfg['rt']}, {cfg['foot']}; speed at 21.5 kpc {d.get('v_at_21.5kpc', 0):.0f} km/s; "
      f"pericentres at t {[round(x,2) for x in out['peri_t']]} Gyr, d {[round(x,1) for x in out['peri_d']]} kpc; runtime {d['runtime_s']:.0f} s")
    for lab, r_ in (("best (morphology ok)", best), ("best (any)", anyb), ("final", fin)):
        if r_ is None: P(f"   {lab}: none"); continue
        P(f"   {lab}: t {r_['t']:.2f} Gyr, f* {r_['f_star']:.3f}, f_cold {r_['f_dust']:.3f}, R_e {r_['Re']:.2f}, sigma {r_['sig']:.2f}, cold inside r12 {r_['Mdust_in_r12']:.2e}, S {r_['S']:+.3f}")
    if best is not None:
        for k, v in SIG.items():
            Rb, s = resid(*v, sigB_obs); Rt = Rb - best["S"]
            out["words"][k] = dict(R_tidal=Rt, R2s=Rt + 2 * s, reach=bool(Rt + 2 * s >= 0))
        P("   R_tidal (best, morphology ok): " + "; ".join(f"{k} {w['R_tidal']:+.3f} (R+2s {w['R2s']:+.3f}{', REACH' if w['reach'] else ''})" for k, w in out["words"].items()))
    R[nm] = out
json.dump(R, open(os.path.join(HERE, "tsd4_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "tsd4_grade.out"), "w").write("\n".join(OUT) + "\n")

# reported (added after the first grade, disclosed): median S over all morphology-ok post-pericentre snapshots, so the
# 'best' snapshot's minimum over time is not the only number quoted
P("\nMedian S over morphology-ok post-pericentre snapshots (reported; guards the minimum-over-time choice)")
for nm, out in R.items():
    if not isinstance(out, dict) or "cfg" not in out: continue
    d = json.load(open(os.path.join(HERE, "runs", nm + ".json"))); a0 = A0[out["cfg"]["foot"]]; sn_ = d["snaps"]
    dd = np.array([s["d"] for s in sn_]); peri = [i for i in range(1, len(dd) - 1) if dd[i] < dd[i - 1] and dd[i] <= dd[i + 1]]
    if not peri: continue
    Ss = [2 * math.log10(s["sig"] / sig_an(s["Mstar_bound"], s["Re"], a0)) - cal for i, s in enumerate(sn_)
          if i >= peri[0] and np.isfinite(s.get("sig", np.nan)) and s["f_star"] >= 0.5 and 1.2 <= s["Re"] <= 2.2]
    if not Ss: P(f"   {nm}: none"); continue
    med = float(np.median(Ss)); Rb, s_ = resid(*SIG["fiducial"], sig_an(1.5e8, 1.6, a0))
    out["median_S_ok"] = med; out["n_ok"] = len(Ss)
    P(f"   {nm}: n {len(Ss)}, median S {med:+.3f}, min {min(Ss):+.3f}; fiducial R_tidal+2s at the median {Rb - med + 2*s_:+.3f}")
json.dump(R, open(os.path.join(HERE, "tsd4_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "tsd4_grade.out"), "w").write("\n".join(OUT) + "\n")
