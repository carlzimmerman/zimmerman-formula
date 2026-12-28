"""SPS6: section 1 (A1, A2) and section 2 B1 (orbits) of FROZEN_CRITERIA.md, with known answers.
python3 -B sps6_b1.py            -> sps6_b1.out, sps6_b1.json
python3 -B sps6_b1.py --priceoff -> sps6_priceoff_b1.out, sps6_priceoff_b1.json   (mutation: stirred feels calm, c = 1)
Information only; adopts nothing."""
import sys, json, math
import numpy as np
from sps6_lib import *

OFF = "--priceoff" in sys.argv
TAG = "sps6_priceoff_b1" if OFF else "sps6_b1"
rng = np.random.default_rng(20261227)
L = []
def say(s=""):
    print(s); L.append(s)

say("SPS6 %s. Rules FROZEN_CRITERIA.md (0539e89869). Data LVDB dwarf_mw.csv, dwarf_m31.csv." % ("MUTATION: price off (stirred feels calm; c = 1 in B1)" if OFF else "main run"))
res = {"A1": {}, "B1": {}, "known": {}}

# ---- known answers ----
phi = Phi(1e11, 1e-10, 0.0); r0 = 100 * KPC; vc = math.sqrt(G * 1e11 * MSUN / r0)
ka = apocentre(phi, r0, 0.0, vc * (1 - 1e-9)) / r0
ke = apocentre(phi, r0, 0.0, vc * math.sqrt(1.5)) / r0      # e: apocentre of vt = sqrt(1.5) vc is 3 r0 (Kepler)
say("known: Kepler circular orbit apocentre / radius = %.6f; orbit with v = sqrt(1.5) v_c: apocentre / radius = %.6f (needs 3); %s" % (ka, ke, "PASS" if abs(ka - 1) < 1e-4 and abs(ke / 3 - 1) < 1e-4 else "FAIL"))
res["known"]["kepler"] = ka
th0 = sep_deg(M31["ra"], M31["dec"], M31["ra"], M31["dec"])
vg = v_gsr(np.array([M31["ra"]]), np.array([M31["dec"]]), np.array([M31["vh"]]))[0]
say("known: M31 itself theta = %.2e deg, Delta v = %.2e km/s; v_M31,GSR = %.1f km/s" % (th0, vg - vg * math.cos(math.radians(th0)), vg))

samples = {h_: [props(x, h_) for x in sample(h_)] for h_ in ("mw", "m31")}
raw = {h_: {x["key"]: x for x in sample(h_)} for h_ in ("mw", "m31")}
# transform check against LVDB's own columns
xs = list(raw["mw"].values())
X, V = galactocentric(np.array([float(x["ra"]) for x in xs]), np.array([float(x["dec"]) for x in xs]), np.array([float(x["distance"]) for x in xs]),
                     np.array([float(x["vlos_systemic"]) for x in xs]), np.array([float(x["pmra"]) for x in xs]), np.array([float(x["pmdec"]) for x in xs]))
dgc = np.linalg.norm(X, axis=1); dl = np.array([float(x["distance_gc"]) for x in xs])
vr = np.sum(X * V, axis=1) / dgc
say("known: Galactocentric distance against LVDB distance_gc: largest difference %.2f kpc of %d" % (np.max(np.abs(dgc - dl)), len(xs)))
vgs = v_gsr(np.array([float(x["ra"]) for x in xs]), np.array([float(x["dec"]) for x in xs]), np.array([float(x["vlos_systemic"]) for x in xs]))
vlv = np.array([fnum(x["velocity_gsr"]) if fnum(x["velocity_gsr"]) is not None else np.nan for x in xs])
say("known: GSR speed against LVDB velocity_gsr: largest difference %.1f km/s (Sun's speed differs a little)" % np.nanmax(np.abs(vgs - vlv)))

# ---- A2 ----
ql = Q_lo()
say(); say("A2: Q_lo (interior of SPS1's 1e12 Msun host at r_sp = 0.3 Mpc) = %.2e Msun pc^-3 (km/s)^-3" % ql)
for h_ in ("mw", "m31"):
    qs = [(p["key"], p["Q"]) for p in samples[h_] if p["Q"]]
    say("  %s: Q_own of %d satellites with a spread: %.1e to %.1e (all above Q_lo: %s)" % (h_, len(qs), min(q for _, q in qs), max(q for _, q in qs), all(q > ql for _, q in qs)))
res["Q_lo"] = ql

# ---- A1 ----
VERS = [("a1", None)] + [("a3", e) for e in EPS]
def vname(v, e): return v if e is None else "%s eps=%g" % (v, e)
say(); say("A1: pass if d_eq >= r_1/2 (3D). Columns: per footing, version, host mass row; number passing of the sample; names at nominal")
for foot, a0 in FOOT.items():
    for v, e in VERS:
        for h_ in ("mw", "m31"):
            line = []
            for row in ("low", "nominal", "high"):
                ps = [p for p in samples[h_] if deq(p["Ms"], p["r"], MB[h_][row], a0, v, e) >= p["r12"]]
                line.append(len(ps))
                if row == "nominal":
                    names = [p["key"] for p in ps]
                    res["A1"]["%s|%s|%s" % (foot, vname(v, e), h_)] = names
            say("  %-9s %-12s %-3s sample %2d: pass low/nominal/high M_b = %d / %d / %d : %s" % (foot, vname(v, e), h_, len(samples[h_]), *line, ", ".join(names)))

# d_eq / r_1/2 table, a1 canonical nominal
say(); say("d_eq / r_1/2 at nominal M_b, a1 (footing-free) and a3 eps=0.1 canonical; Q_own; s_*")
for h_ in ("mw", "m31"):
    for p in sorted(samples[h_], key=lambda p: -deq(p["Ms"], p["r"], MB[h_]["nominal"], 1e-10, "a1") / p["r12"]):
        d1 = deq(p["Ms"], p["r"], MB[h_]["nominal"], FOOT["canonical"], "a1")
        d3 = deq(p["Ms"], p["r"], MB[h_]["nominal"], FOOT["canonical"], "a3", 0.1)
        say("  %-3s %-18s r %5.0f kpc  M* %.1e  r1/2 %5.0f pc  d_eq a1 %6.0f pc (%.2f)  a3 %5.0f pc (%.2f)  Q_own %s  s_* %.3f" % (
            h_, p["key"], p["r"], p["Ms"], p["r12"], d1, d1 / p["r12"], d3, d3 / p["r12"], "%.1e" % p["Q"] if p["Q"] else "  -  ", p["s_star"]))

# L range: largest d_eq among passing satellites
for foot, a0 in FOOT.items():
    for v, e in VERS:
        best = 0
        for h_ in ("mw", "m31"):
            for p in samples[h_]:
                d = deq(p["Ms"], p["r"], MB[h_]["nominal"], a0, v, e)
                if d >= p["r12"]:
                    best = max(best, d)
        say("  L that lets any satellite be stirred, %s %s: L <= %.0f pc" % (foot, vname(v, e), best))
        res.setdefault("Lmax", {})["%s|%s" % (foot, vname(v, e))] = best

# ---- B1 ----
def word(N, U, n95):
    if N < 3:
        return "CANNOT TELL"
    if U >= 0.5 * N and n95 >= 3:
        return "EXCLUDED"
    if U >= 0.25 * N or n95 >= 2:
        return "STRAINED"
    return "ALLOWED"

NMC = 1000
say(); say("B1: transient = apocentre beyond 1 Mpc in Phi_eff = -G M_b/r + c Phi_h, c = %s" % ("1 (price off)" if OFF else "s_* f, f = 1"))
draws = {}
for k, x in raw["mw"].items():
    dm = float(x["distance_modulus"]) if fnum(x["distance_modulus"]) else 5 * np.log10(float(x["distance"]) * 100)
    d = 10 ** ((rng.normal(dm, err(x, "distance_modulus") or 1e-9, NMC) - 10) / 5)
    vl = rng.normal(float(x["vlos_systemic"]), err(x, "vlos_systemic") or 1e-9, NMC)
    pa = rng.normal(float(x["pmra"]), err(x, "pmra") or 1e-9, NMC); pd = rng.normal(float(x["pmdec"]), err(x, "pmdec") or 1e-9, NMC)
    Xd, Vd = galactocentric(np.full(NMC, float(x["ra"])), np.full(NMC, float(x["dec"])), d, vl, pa, pd)
    r = np.linalg.norm(Xd, axis=1); vr_ = np.sum(Xd * Vd, axis=1) / r; vt_ = np.sqrt(np.maximum(np.sum(Vd ** 2, axis=1) - vr_ ** 2, 0))
    draws[k] = (r * KPC, vr_ * KMS, vt_ * KMS)
m31g = {}
for k, x in raw["m31"].items():
    th = sep_deg(float(x["ra"]), float(x["dec"]), M31["ra"], M31["dec"])
    dv = v_gsr(np.array([float(x["ra"])]), np.array([float(x["dec"])]), np.array([float(x["vlos_systemic"])]))[0] - vg * math.cos(math.radians(th))
    v = abs(dv) - M31["vt"] * math.sin(math.radians(th)) - 2 * err(x, "vlos_systemic")
    m31g[k] = (M31["d"] * math.sin(math.radians(th)), max(v, 0.0), dv, th)

for foot, a0 in FOOT.items():
    for v, e in VERS:
        for row in ("high", "nominal"):
            for h_ in ("mw", "m31"):
                names = res["A1"]["%s|%s|%s" % (foot, vname(v, e), h_)]
                ps = {p["key"]: p for p in samples[h_]}
                out = []
                for k in names:
                    c = 1.0 if OFF else ps[k]["s_star"] * 1.0
                    phi = Phi(MB[h_][row], a0, c)
                    if h_ == "mw":
                        r, vr_, vt_ = draws[k]
                        p = float(np.mean(transient(phi, r, vr_, vt_)))
                        ap = apocentre(phi, float(np.median(r)), float(np.median(vr_)), float(np.median(vt_))) / KPC
                    else:
                        R, vv, dv, th = m31g[k]
                        p = float(transient(phi, np.array([R * KPC]), np.array([0.0]), np.array([vv * KMS]))[0])
                        ap = apocentre(phi, R * KPC, 0.0, vv * KMS) / KPC
                    out.append((k, p, ap))
                N = len(out); U = sum(o[1] for o in out); n95 = sum(o[1] >= 0.95 for o in out)
                w = word(N, U, n95)
                res["B1"]["%s|%s|%s|%s" % (foot, vname(v, e), row, h_)] = dict(N=N, U=U, n95=n95, word=w, sats={o[0]: [o[1], o[2]] for o in out})
                say("  %-9s %-12s M_b %-7s %-3s N %2d  U %5.2f  p>=0.95: %2d  -> %s" % (foot, vname(v, e), row, h_, N, U, n95, w))
                if v == "a1" or (v == "a3" and e == 0.1):
                    for o in out:
                        say("       %-18s p_tr %.3f  apocentre (median draw) %s kpc" % (o[0], o[1], "inf" if not np.isfinite(o[2]) else "%.0f" % o[2]))
# by hand beside: Magellanic Clouds
say(); say("Beside, not in the vote: Magellanic Clouds, Newton of M_b high only (c = 0)%s" % (" [price off: c = 1]" if OFF else ""))
for x in read("dwarf_mw.csv"):
    if x["key"] in ("lmc", "smc"):
        Xd, Vd = galactocentric(np.array([float(x["ra"])]), np.array([float(x["dec"])]), np.array([float(x["distance"])]), np.array([float(x["vlos_systemic"])]), np.array([float(x["pmra"])]), np.array([float(x["pmdec"])]))
        r = np.linalg.norm(Xd); sp = np.linalg.norm(Vd)
        for foot, a0 in FOOT.items():
            phi = Phi(MB["mw"]["high"], a0, 1.0 if OFF else 0.0)
            vr_ = float(np.dot(Xd[0], Vd[0]) / r); vt_ = math.sqrt(max(sp ** 2 - vr_ ** 2, 0))
            say("  %s %s: r %.1f kpc, speed %.0f km/s, Newton escape speed %.0f km/s, apocentre %s kpc" % (
                x["key"], foot, r, sp, math.sqrt(2 * G * MB["mw"]["high"] * MSUN / (r * KPC)) / KMS, "%.0f" % (apocentre(phi, r * KPC, vr_ * KMS, vt_ * KMS) / KPC)))
json.dump(res, open(TAG + ".json", "w"), indent=1, default=float)
open(TAG + ".out", "w").write("\n".join(L) + "\n")

# ---- rows: A1 decided at the low and high host masses, B1 at the high (vote) mass ----
say(); say("Rows: A1 at M_b low / high (in place of nominal), B1 at M_b high")
rows_out = {}
for foot, a0 in FOOT.items():
    for v, e in VERS:
        for arow in ("low", "high"):
            for h_ in ("mw", "m31"):
                ps = [p for p in samples[h_] if deq(p["Ms"], p["r"], MB[h_][arow], a0, v, e) >= p["r12"]]
                out = []
                for p in ps:
                    phi = Phi(MB[h_]["high"], a0, 1.0 if OFF else p["s_star"])
                    if h_ == "mw":
                        r, vr_, vt_ = draws[p["key"]]; out.append(float(np.mean(transient(phi, r, vr_, vt_))))
                    else:
                        R, vv, dv, th = m31g[p["key"]]; out.append(float(transient(phi, np.array([R * KPC]), np.array([0.0]), np.array([vv * KMS]))[0]))
                N = len(out); U = sum(out); n95 = sum(o >= 0.95 for o in out)
                rows_out["%s|%s|A1 %s|%s" % (foot, vname(v, e), arow, h_)] = dict(N=N, U=U, n95=n95, word=word(N, U, n95))
                if N:
                    say("  %-9s %-12s A1 at %-4s %-3s N %2d U %5.2f p>=0.95: %d -> %s  (%s)" % (foot, vname(v, e), arow, h_, N, U, n95, word(N, U, n95), ", ".join(p["key"] for p in ps)))
res["rows"] = rows_out
json.dump(res, open(TAG + ".json", "w"), indent=1, default=float)
open(TAG + ".out", "w").write("\n".join(L) + "\n")
