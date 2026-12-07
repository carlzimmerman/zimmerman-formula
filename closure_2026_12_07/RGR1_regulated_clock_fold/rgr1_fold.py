"""RGR1 (b): GDS1's missing stage 3. X14's F1c planar label system (Theta = 0, mu_K = 0) integrated numerically,
with X14's C1 (continuity flux -(B/K) v_zz) and C2 (planar kernel (1/2) sign(u)(1 - e^{-|u|/l})) regulators.

The record has no form-B 1+1D numerical solver (RECORD_CHECK.md); X14's folds are closed forms. Criteria:
RGR1_CRITERIA.md (282acda9b1 / origin 749c62bfba). Fold units: K = 1, sheet field g = K Sigma_b / 2 = 1, w = 1, a0 = 1.
Run:  OMP_NUM_THREADS=1 nice -n 19 python3 rgr1_fold.py            (exit 0 when every control passes)
      OMP_NUM_THREADS=1 nice -n 19 python3 rgr1_fold.py --mutate   (PC pressure sign flipped: PC must cross, exit 1)
kappa = 1/2 FITTED. Adopts nothing.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import json
import math
import signal
import sys
import time

import numpy as np

np.seterr(all="ignore")
MUTATE = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "_MUTATE" if MUTATE else ""
OUT, RES = [], {"mutate": MUTATE, "runs": []}
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))

KF, A0, SIGB, H_SLAB, LB, W0 = 1.0, 1.0, 2.0, 2e-3, 3.0, 1.0
RHO_CH = 0.5 * A0 / (KF * LB)          # 1/6: max |K P| = 0.5 a0
T_END, DT0 = 1.5, 2.5e-4
TAU_F = W0 / (KF * SIGB)               # X14 F2: 0.5


def log(s=""):
    print(s, flush=True)
    OUT.append(s)


class Saturated(Exception):
    pass


def U(y):
    return A0 * y / (A0 - np.abs(y))


def expsum(xs, xm, m, l):
    """sum_i m_i sign(x - xm_i) e^{-|x - xm_i|/l} at sorted label positions xs (cells xm sorted). O(N) recursion."""
    # every term underflows to 0.0 in float64 when spacing / l > 1490: same numbers. A trial stage past a crossing has
    # its exponents clipped at 0 below; that step is then flagged CROSSING.
    if l <= 0 or (0.5 * np.min(np.diff(xs))) / l > 745.0:
        return np.zeros_like(xs)
    # left contributions: cells with xm < x ; right: xm > x. Cells i sit between labels i and i+1.
    n = len(xs)
    left = np.zeros(n)
    acc = 0.0
    for j in range(1, n):                       # cell j-1 lies left of label j
        acc = acc * math.exp(min(0.0, -(xs[j] - xs[j - 1]) / l)) + m[j - 1] * math.exp(min(0.0, -(xs[j] - xm[j - 1]) / l))
        left[j] = acc
    right = np.zeros(n)
    acc = 0.0
    for j in range(n - 2, -1, -1):              # cell j lies right of label j
        acc = acc * math.exp(min(0.0, -(xs[j + 1] - xs[j]) / l)) + m[j] * math.exp(min(0.0, -(xm[j] - xs[j]) / l))
        right[j] = acc
    return left - right


def rhs(state, p):
    x, v, S = state
    P = S - 0.5 * (S[0] + S[-1])
    y = KF * P
    if np.max(np.abs(y)) >= A0 * (1 - 1e-6):
        raise Saturated()
    acc = U(y) - y                                            # X14 F1c: Xi_z - phi_z(clock) = U(K P) - K P (l = 0)
    acc = acc - KF * SIGB * np.clip(x / H_SLAB, -0.5, 0.5)    # baryon slab, Newton (l = 0 part)
    l = p["l"]
    if l > 0:
        acc = acc + (KF * SIGB / (2 * H_SLAB)) * l * (np.exp(-np.abs(x - H_SLAB / 2) / l) - np.exp(-np.abs(x + H_SLAB / 2) / l))
        m = np.diff(S)
        if np.any(m != 0):
            xm = 0.5 * (x[1:] + x[:-1])
            acc = acc + 0.5 * KF * expsum(x, xm, m, l)
    if p["cp2"] != 0:                                         # planted isothermal pressure (PC)
        dx = np.diff(x)
        lnr = np.log(np.diff(S) / dx)
        g = np.zeros_like(x)
        g[1:-1] = (lnr[1:] - lnr[:-1]) / (0.5 * (x[2:] - x[:-2]))
        acc = acc - p["cp2"] * g
    dS = np.zeros_like(S)
    if p["B"] != 0:
        h1 = x[1:-1] - x[:-2]
        h2 = x[2:] - x[1:-1]
        vzz = 2 * (h1 * v[2:] - (h1 + h2) * v[1:-1] + h2 * v[:-2]) / (h1 * h2 * (h1 + h2))
        dS[1:-1] = (p["B"] / KF) * vzz
    return np.array([v, acc, dS])


def run(name, stream, N, B=0.0, l=0.0, cp2=0.0, dt=DT0):
    q = np.linspace(-LB, LB, N)
    x = q.copy()
    v = -W0 * np.ones(N)
    S = (q + LB) * (RHO_CH if stream == "Ch" else 0.0)
    if B != 0:                                                # CFL for the C1 wave, c^2 = B (M - 1) <= 3 B
        dt = min(dt, 0.2 * (2 * LB / N) / math.sqrt(3 * abs(B) + 1e-300))
    p = {"B": B, "l": l, "cp2": cp2}
    st = np.array([x, v, S])
    S0tot = S[-1] - S[0]
    t, ev, tev = 0.0, "NONE", None
    dmin_prev = np.min(np.diff(st[0]))
    maxKP = float(np.max(np.abs(KF * (S - 0.5 * (S[0] + S[-1])))))
    t0 = time.time()
    nstep = int(round(T_END / dt))
    try:
        for _ in range(nstep):
            if STOP["flag"]:
                ev = "STOPPED"
                break
            k1 = rhs(st, p)
            k2 = rhs(st + 0.5 * dt * k1, p)
            k3 = rhs(st + 0.5 * dt * k2, p)
            k4 = rhs(st + dt * k3, p)
            new = st + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
            dmin = np.min(np.diff(new[0]))
            if not np.all(np.isfinite(new)):
                ev, tev = "NONFINITE", t + dt
                break
            if dmin <= 0:
                ev, tev = "CROSSING", t + dt * dmin_prev / (dmin_prev - dmin)
                break
            st, t, dmin_prev = new, t + dt, dmin
            Sx = st[2]
            maxKP = max(maxKP, float(np.max(np.abs(KF * (Sx - 0.5 * (Sx[0] + Sx[-1]))))))
    except Saturated:
        ev, tev = "SATURATION", t
    cons = abs((st[2][-1] - st[2][0]) - S0tot) / (abs(S0tot) if S0tot != 0 else 1.0)
    row = {"name": name, "stream": stream, "N": N, "dt": dt, "B": B, "l": l, "cp2": cp2, "event": ev,
           "t_event": tev, "t_reached": t, "max_KP_over_a0": maxKP / A0, "charge_cons_rel": cons,
           "secs": round(time.time() - t0, 1)}
    RES["runs"].append(row)
    log(f"  {name:34s} {stream:2s} N {N:5d} dt {dt:.2e}: {ev:10s} t {('%.6f' % tev) if tev is not None else '-':>9s} "
        f"(reached {t:.4f}); max|KP|/a0 {maxKP / A0:.6f}; charge cons {cons:.1e}; {row['secs']} s")
    return row


# ------------------------------------------------------------------ physical regulator values in fold units
C = 299792458.0
MPC = 3.0856775814913673e22
H0 = 67.2e3 / MPC
muP9, muS4 = 1e9 / MPC, 0.1 / MPC
W_PHYS = 68.75e3
A0S = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
beta = lambda mu: 2 * H0 ** 2 / (C ** 2 * mu ** 2 - 3 * H0 ** 2)
Bphys = lambda b: b * C ** 2 / (2 + 3 * b)
B_P9 = Bphys(beta(muP9)) / W_PHYS ** 2
B_S4 = Bphys(beta(muS4)) / W_PHYS ** 2
L_FOLD = {f: W_PHYS ** 2 / a for f, a in A0S.items()}
L_P = {f: 38.6e-6 / L_FOLD[f] for f in A0S}
log("RGR1 (b): X14 F1c planar label system with C1 / C2 (mu_K = 0, Theta = 0), fold units")
log(f"  beta_max(P9) {beta(muP9):.4e} -> B_fold {B_P9:.4e}; beta_max(0.1/Mpc) {beta(muS4):.4e} -> B_fold {B_S4:.4e} (info)")
log(f"  L_fold = w^2/a0 = {L_FOLD['canonical']:.4e} / {L_FOLD['alt']:.4e} m -> l_fold(38.6 um) {L_P['canonical']:.4e} / "
    f"{L_P['alt']:.4e} (canonical / alt)")
RES["inputs"] = {"beta_P9": beta(muP9), "B_fold_P9": B_P9, "beta_S4": beta(muS4), "B_fold_S4": B_S4, "L_fold_m": L_FOLD,
                 "l_fold": L_P, "w_kms": W_PHYS / 1e3, "tau_f_X14": TAU_F, "rho_ch": RHO_CH}
lP = max(L_P.values())        # the larger of the two (alt has the smaller L_fold), i.e. the stronger C2

GRADED = [("(i) C1 at beta_max(P9)", dict(B=B_P9)), ("(ii) C2 at l = 38.6 um", dict(l=lP)),
          ("(iii) C1 + C2", dict(B=B_P9, l=lP))]
INFO = [("info C1 B 1e-2", dict(B=1e-2)), ("info C1 B 1", dict(B=1.0)), ("info C1 B 1e2", dict(B=1e2)),
        ("info C1 beta_max(0.1/Mpc)", dict(B=B_S4)), ("info C2 l 1e-3", dict(l=1e-3)),
        ("info C2 l 1e-2", dict(l=1e-2)), ("info C2 l 1e-1", dict(l=1e-1))]
CP2 = (-4.0 if MUTATE else 4.0)              # c_p = 2 w

ladder = {}
for N, dt in ((1500, DT0), (3000, DT0), (6000, DT0), (6000, DT0 / 2)):
    key = f"N{N}_dt{dt:.3e}"
    log("")
    log(f"RUNG {key}")
    R = {}
    for stream in ("Z", "Ch"):
        R[("control", stream)] = run("control (no regulator)", stream, N, dt=dt)
        for nm, kw in GRADED:
            R[(nm, stream)] = run(nm, stream, N, dt=dt, **kw)
    if (N, dt) in ((6000, DT0),):
        R[("PC", "Ch")] = run(f"PC planted pressure cp^2 {CP2:+.0f}", "Ch", N, cp2=CP2, dt=dt)
        for stream in ("Z", "Ch"):
            for nm, kw in INFO:
                R[(nm, stream)] = run(nm, stream, N, dt=dt, **kw)
    ladder[key] = R
    if STOP["flag"]:
        break


def word(row, ctrl):
    if row["event"] == "SATURATION":
        return "SATURATES"
    if row["event"] == "CROSSING":
        rel = row["t_event"] / ctrl["t_event"] - 1 if ctrl["event"] == "CROSSING" else float("nan")
        if abs(rel) <= 1e-3:
            return "FOLDS"
        return "CROSSES LATE" if rel > 0 else "CROSSES EARLY"
    if row["event"] == "NONE":
        return "REGULARISED"
    return "NOT EVALUABLE (" + row["event"] + ")"


log("")
log("CONTROLS")
top = ladder.get(f"N6000_dt{DT0:.3e}", {})
ctrl = {}
fails = []
if top:
    cz, cc = top[("control", "Z")], top[("control", "Ch")]
    k0 = cz["event"] == "CROSSING" and abs(cz["t_event"] / TAU_F - 1) <= 0.02
    log(f"  K0  Z control crosses at {cz['t_event']} vs X14 tau_f {TAU_F} (2 %): {'PASS' if k0 else 'FAIL'}")
    k0c = cc["event"] == "CROSSING"
    log(f"  K0c Ch control crosses: {cc['event']} at {cc['t_event']}: {'PASS' if k0c else 'FAIL'}")
    k1 = all(r["charge_cons_rel"] <= 1e-12 for R_ in ladder.values() for r in R_.values())
    log(f"  K1  charge conserved to 1e-12 in every run: {'PASS' if k1 else 'FAIL'} "
        f"(worst {max(r['charge_cons_rel'] for R_ in ladder.values() for r in R_.values()):.1e})")
    pc = top.get(("PC", "Ch"))
    kpc = pc is not None and pc["event"] == "NONE"
    log(f"  PC  planted pressure (cp^2 {CP2:+.0f}) must not cross: {pc['event'] if pc else '-'}: {'PASS' if kpc else 'FAIL'}")
    # K2 ladder on graded + control rows
    k2rows = []
    pairs = [(f"N3000_dt{DT0:.3e}", f"N6000_dt{DT0:.3e}"), (f"N6000_dt{DT0 / 2:.3e}", f"N6000_dt{DT0:.3e}")]
    k2 = True
    for a, b in pairs:
        if a not in ladder or b not in ladder:
            k2 = False
            continue
        for key_ in ladder[b]:
            if key_ not in ladder[a]:
                continue
            ra, rb = ladder[a][key_], ladder[b][key_]
            wa, wb = word(ra, ladder[a][("control", key_[1])]), word(rb, ladder[b][("control", key_[1])])
            if ra["t_event"] and rb["t_event"]:
                rel = abs(ra["t_event"] / rb["t_event"] - 1)
            else:
                rel = 0.0 if ra["event"] == rb["event"] else float("inf")
            ok = rel < 1e-2 and wa == wb
            k2 &= ok
            k2rows.append({"pair": f"{a} vs {b}", "run": f"{key_[0]} {key_[1]}", "rel": rel, "words": [wa, wb], "ok": ok})
            log(f"  K2  {a} vs {b}: {key_[0]:28s} {key_[1]:2s} rel {rel:.2e} words {wa} / {wb}: {'ok' if ok else 'FAIL'}")
    RES["K2"] = k2rows
    ctrl = {"K0": k0, "K0c": k0c, "K1": k1, "PC": kpc, "K2": k2}
    fails = [n for n, ok in ctrl.items() if not ok]
RES["controls"] = ctrl

log("")
log("WORDS (N 6000, dt 2.5e-4)")
words = {}
if top:
    for nm, _ in GRADED + INFO:
        ws = {}
        for stream in ("Z", "Ch"):
            if (nm, stream) in top:
                ws[stream] = word(top[(nm, stream)], top[("control", stream)])
        if any(w_ == "SATURATES" for w_ in ws.values()):
            wb_ = "SATURATES"
        elif any(w_ == "FOLDS" for w_ in ws.values()):
            wb_ = "FOLDS"
        elif any(w_.startswith("CROSSES") for w_ in ws.values()):
            wb_ = "CROSSES LATE / EARLY"
        elif all(w_ == "REGULARISED" for w_ in ws.values()):
            wb_ = "REGULARISES"
        else:
            wb_ = "NOT EVALUABLE"
        if fails and not nm.startswith("info"):
            wb_ = f"NOT EVALUABLE (controls {fails}); as run: {wb_}"
        words[nm] = {"per_stream": ws, "word": wb_}
        tz, tc = top[(nm, "Z")]["t_event"], top[(nm, "Ch")]["t_event"]
        log(f"  {nm:30s} Z {ws.get('Z'):14s} Ch {ws.get('Ch'):14s} -> {wb_}   (t: Z {tz}, Ch {tc}; max|KP|/a0 Ch "
            f"{top[(nm, 'Ch')]['max_KP_over_a0']:.6f})")
RES["words"] = words
RES["fails"] = fails
with open(os.path.join(HERE, f"rgr1_fold{TAG}.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, f"rgr1_fold{TAG}.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(1 if (fails or STOP["flag"]) else 0)
