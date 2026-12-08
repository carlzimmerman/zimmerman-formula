#!/usr/bin/env python3
"""SWE1: the no-go's supply leg (NOGO1 route C2) with the galaxy in the actual external field.
Runs once, to the frozen SWE1_CRITERIA.md. Usage:
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B swe1.py            -> swe1.out, swe1.json
    SWE1_MUTATE=1 OMP_NUM_THREADS=1 nice -n 15 python3 -I -B swe1.py -> swe1_MUTATE.out, swe1_MUTATE.json
Units: accelerations in a0, radii in r_M = sqrt(G M_b / a0), masses in M_b. The law: nu(y) = 1/2 + sqrt(1/4 + 1/y).
Information only. Adopts nothing. Changes no gate word. G0b stays FAILS whatever this prints.
kappa = 1/2 and 5.41 FITTED. No fetch."""
import hashlib, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
MUT = os.environ.get("SWE1_MUTATE", "") == "1"; TAG = "swe1_MUTATE" if MUT else "swe1"
T0 = time.time(); LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}            # m s^-2, never pooled
XS = {"canonical": 59.49, "alt": 59.50}                        # supply, M_b (NOGO1 N12)
G_MW = 1.191e-12                                               # m s^-2, hunt item 81, read as the actual acceleration
PRIMARY_FIXED = (0.01, 0.02); INFO_FIELDS = (0.0033, 0.005, 0.03, 0.05)
NQ = 200                                                       # Gauss-Legendre nodes per angular piece

_GL = {}
def gl(n):
    if n not in _GL: _GL[n] = np.polynomial.legendre.leggauss(n)
    return _GL[n]
def quad(f, a, b, n=NQ):
    xi, w = gl(n); h = 0.5 * (b - a); m = 0.5 * (a + b); return h * float(np.sum(w * f(m + h * xi)))
def nu(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)
def eN_of(e): return e if MUT else e * e / (1.0 + e)           # MUTATE: the Newtonian-source reading e_N := e
def X_iso(x): return (math.sqrt(1.0 + 4.0 * x * x) - 1.0) / 2.0
def L_of(y): v = nu(y); return -1.0 / (y * v * (2.0 * v - 1.0))  # d ln nu / d ln y
def X_tot_general(eN): return nu(eN) * (1.0 + L_of(eN) / 3.0) - 1.0
def X_tot_closed(e): return (1.0 + e) * (5.0 + 3.0 * e) / (3.0 * e * (2.0 + e)) - 1.0   # criteria section 2 (actual-field reading)
def X_H3_closed(e): return math.asin(1.0 / math.sqrt(2.0 + e)) * (1.0 + e) ** 1.5 / e - 1.0
def X_H3_quad(e, n=400):
    mu_e = e / (1.0 + e); L = 1.0 / (1.0 + e); k2 = L / (1.0 + L)
    return quad(lambda m: 0.5 / (mu_e * math.sqrt(1.0 + L) * np.sqrt(1.0 - k2 * m * m)), -1.0, 1.0, n) - 1.0

def Q_mu(x, eN, panels=400, n=64):
    """The criteria's formula, literally: (x^2/2) Int [nu(s) - 1] (1/x^2 - e_N mu) dmu, composite Gauss-Legendre in mu
    (panels graded toward mu = 1, where the two Newtonian fields can cancel)."""
    y = 1.0 / (x * x)
    def f(m):
        s = np.sqrt(y * y + eN * eN - 2.0 * eN * y * m); return (0.5 + np.sqrt(0.25 + 1.0 / s) - 1.0) * (y - eN * m)
    edges = [1.0 - 2.0 * (1.0 - j / panels) ** 4 for j in range(panels + 1)]
    return 0.5 * x * x * sum(quad(f, a, b, n) for a, b in zip(edges[:-1], edges[1:]))

def Q_gauss(x, eN, n=NQ):
    """Same integral in the variable s (mu = (y^2 + e_N^2 - s^2)/(2 e_N y)), then t = sqrt(s) so the integrand is analytic:
    Q = [1/(4 e_N y^3)] Int_{|y-e_N|}^{y+e_N} [nu(s) - 1] (y^2 - e_N^2 + s^2) s ds.
    For y < e_N the uniform term is taken out by hand: Q = (nu_e - 1) + [1/(4 e_N y^3)] Int [nu(s) - nu_e](...) s ds,
    with nu(s) - nu_e = -(s - e_N) / (s e_N D), D = sqrt(1/4 + 1/s) + sqrt(1/4 + 1/e_N) (no cancellation)."""
    y = 1.0 / (x * x)
    if eN == 0.0: return Q_mu(x, 0.0, 1, 64)
    pref = 1.0 / (4.0 * eN * y ** 3)
    if y >= eN:
        A = (y - eN) * (y + eN)
        f = lambda t: (-0.5 * t * t + t * np.sqrt(0.25 * t * t + 1.0)) * (A + t ** 4) * 2.0 * t
        return pref * quad(f, math.sqrt(y - eN), math.sqrt(y + eN), n)
    nue = nu(eN); cst = nue - 0.5
    if y <= 0.5 * eN:
        def f(u):
            s = eN + u; D = np.sqrt(0.25 + 1.0 / s) + cst; return -u * (y * y + u * (2.0 * eN + u)) / (eN * D)
        return (nue - 1.0) + pref * quad(f, -y, y, n)
    r = math.sqrt(eN)
    def f(t):
        u = (t - r) * (t + r); tD = np.sqrt(0.25 * t * t + 1.0) + t * cst
        return -u * (y * y + u * (2.0 * eN + u)) / eN * (t / tD) * 2.0 * t
    return (nue - 1.0) + pref * quad(f, math.sqrt(eN - y), math.sqrt(eN + y), n)

def mu_roots(y, eN):
    d = 3.0 * eN * eN - 2.0 * y * y
    if d <= 0.0: return None
    r = math.sqrt(d); return ((2.0 * y - r) / (3.0 * eN), (2.0 * y + r) / (3.0 * eN))   # (mu_-, mu_+)
def neg_fraction(x, eN):
    y = 1.0 / (x * x); mr = mu_roots(y, eN)
    if mr is None: return 0.0
    return 0.5 * (min(1.0, mr[1]) - max(-1.0, mr[0]))

def ang(y, eN, ta, tb, n):
    """Int over one mu-piece of |nu'(s)| s (3 c^2 - 1) dmu, in t = sqrt(s):
    [1/(e_N y)] Int_{ta}^{tb} [3 (e_N^2 - y^2 - t^4)^2 / (4 y^2) - t^4] / (t^2 sqrt(t^2/4 + 1)) dt."""
    if tb <= ta: return 0.0
    A = (eN - y) * (eN + y)
    f = lambda t: (3.0 * (A - t ** 4) ** 2 / (4.0 * y * y) - t ** 4) / (t * t * np.sqrt(0.25 * t * t + 1.0))
    return quad(f, ta, tb, n) / (eN * y)
def shell(x, eN, n):
    """(I_plus, I_minus): the positive and negative parts of Int |nu'| s (3c^2 - 1) dmu on the shell of radius x."""
    y = 1.0 / (x * x); tmin = math.sqrt(abs(y - eN)); tmax = math.sqrt(y + eN); mr = mu_roots(y, eN)
    if mr is None: return ang(y, eN, tmin, tmax, n), 0.0
    tp = max(tmin, min(tmax, (max(0.0, y * y + eN * eN - 2.0 * eN * y * min(1.0, mr[1]))) ** 0.25))
    tm = max(tmin, min(tmax, (max(0.0, y * y + eN * eN - 2.0 * eN * y * max(-1.0, mr[0]))) ** 0.25))
    return ang(y, eN, tmin, tp, n) + ang(y, eN, tm, tmax, n), ang(y, eN, tp, tm, n)
X0 = 1.0e-3
def volume(X, eN, n=NQ, dl=0.1, ng=16):
    """(B_plus, B_minus)(<X): B = Int dln x I(x)/2, composite Gauss-Legendre in ln x, graded toward the lobe onset and
    the radius where the two Newtonian fields cancel on the axis. Inside X0 the isolated formula (relative error ~e_N X0^2)."""
    lo, hi = math.log(X0), math.log(X); majors = [lo]
    for xb in ((2.0 / 3.0) ** 0.25 / math.sqrt(eN), 1.0 / math.sqrt(eN)):
        lb = math.log(xb)
        if lo < lb < hi: majors.append(lb)
    majors.append(hi); pts = set(majors)
    for i in range(len(majors) - 1):
        a, b = majors[i], majors[i + 1]; m = max(1, int(math.ceil((b - a) / dl)))
        for j in range(1, m): pts.add(a + (b - a) * j / m)
    for lb in majors[1:-1]:
        for j in range(1, 13):
            for sgn in (-1.0, 1.0):
                p = lb + sgn * dl * 2.0 ** (-j)
                if lo < p < hi: pts.add(p)
    pts = sorted(pts); xi, w = gl(ng); bp = X_iso(X0); bm = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        h = 0.5 * (b - a); mid = 0.5 * (a + b)
        for k in range(ng):
            ip, im = shell(math.exp(mid + h * xi[k]), eN, n); bp += h * w[k] * 0.5 * ip; bm += h * w[k] * 0.5 * im
    return bp, bm

def bisect(f, lo, hi, tol=1e-13):
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0.0: return None
    for _ in range(200):
        m = math.sqrt(lo * hi); fm = f(m)
        if flo * fm <= 0.0: hi, fhi = m, fm
        else: lo, flo = m, fm
        if hi / lo - 1.0 < tol: break
    return math.sqrt(lo * hi)
def e_star_cell(x, Xs): return bisect(lambda e: Q_gauss(x, eN_of(e)) - Xs, 1.0e-5, 1.0)
def e_star_sat(Xs, fn): return bisect(lambda e: fn(e) - Xs, 1.0e-5, 1.0)

def main():
    crit = os.path.join(HERE, "SWE1_CRITERIA.md"); sha = hashlib.sha256(open(crit, "rb").read()).hexdigest()
    say(f"SWE1 {'MUTATE (Newtonian-source reading e_N := e)' if MUT else 'main run'}; criteria sha256 {sha}")
    H = json.load(open(os.path.join(ROOT, "closure_2026_11_22", "HRE1_held_region_edge", "hre1_numbers.json")))["cells"]
    E = json.load(open(os.path.join(ROOT, "closure_2026_12_08", "EFG1_external_field_on_g11a", "efg1.json")))["controls"]["K1d_2D"]
    cells = {f: [c for c in H if c["footing"] == f] for f in A0}
    assert all(len(v) == 12 for v in cells.values())
    eMW = {f: G_MW / A0[f] for f in A0}
    prim = {f: (0.01, eMW[f], 0.02) for f in A0}; plab = ("0.01", "e_MW", "0.02")
    say(f"Milky Way's actual field: e = {eMW['canonical']:.6f} (canonical) / {eMW['alt']:.6f} (alt) a0")
    Xtot = (lambda e: X_tot_general(eN_of(e)))
    ctl = {}; failed = []
    def control(name, ok, **kw):
        ctl[name] = dict(pass_=bool(ok), **kw)
        if not ok: failed.append(name)
        say(f"  {name}: {'PASS' if ok else 'FAIL'}  " + "  ".join(f"{k}={v:.6g}" if isinstance(v, float) else f"{k}={v}" for k, v in kw.items()))

    say("\nCONTROLS")
    q60 = Q_gauss(60.0, 0.0); worst = max(abs(Q_gauss(c["x_ta"], 0.0) / X_iso(c["x_ta"]) - 1.0) for c in H)
    control("K0a", abs(q60 - 59.5021) <= 1e-4 and worst <= 1e-9, Q60=q60, target=59.5021, worst_rel_24_cells=worst)
    xR = E["x_R"]; k0b = 1.0 + Q_gauss(xR, eN_of(0.02)); rel = abs(k0b / 42.5384327837217 - 1.0)
    control("K0b", rel <= 1e-6, M_eff=k0b, target=42.5384327837217, rel=rel, x_R=xR, efg1_json_gauss_1d=E["a"]["gauss_1d"])
    k1 = {}; ok1 = True
    for f in A0:
        for lab, e in zip(plab, prim[f]):
            q = Q_gauss(1.0e4 / e, eN_of(e)); t = Xtot(e); r = abs(q / t - 1.0); k1[f"{f}:{lab}"] = dict(e=e, Q_far=q, X_tot=t, rel=r); ok1 &= r <= 1e-5
    control("K1", ok1, worst_rel=max(v["rel"] for v in k1.values())); ctl["K1"]["rows"] = k1
    if not MUT:
        dcl = max(abs(X_tot_closed(e) / Xtot(e) - 1.0) for e in (0.0033, 0.005, 0.01, eMW["canonical"], eMW["alt"], 0.02, 0.03, 0.05))
        say(f"  (closed form X_tot(e) against nu(e_N)(1 + L/3) - 1: worst relative difference {dcl:.2e})")
        ctl["K1"]["closed_form_vs_general_worst_rel"] = dcl
    k2 = {}; ok2 = True; VOL = {}
    for f in A0:
        xs = sorted({c["x_ta"] for c in cells[f] if c["z"] == 0.0})
        assert len(xs) == 3
        for x in xs:
            bp, bm = volume(x, eN_of(0.02)); VOL[(x, 0.02)] = (bp, bm); q = Q_gauss(x, eN_of(0.02)); r = abs((bp + bm) / q - 1.0)
            k2[f"{f}:x_ta={x:.4f}"] = dict(B_plus=bp, B_minus=bm, Q=q, rel=r); ok2 &= r <= 1e-4
    control("K2", ok2, worst_rel=max(v["rel"] for v in k2.values())); ctl["K2"]["rows"] = k2
    k3 = {str(e): neg_fraction(100.0 / e, eN_of(e)) for e in (0.01, eMW["canonical"], eMW["alt"], 0.02)}
    control("K3", all(abs(v - 1.0 / math.sqrt(3.0)) <= 1e-3 for v in k3.values()), worst_abs=max(abs(v - 1.0 / math.sqrt(3.0)) for v in k3.values()), target=1.0 / math.sqrt(3.0))
    k4 = max(abs(X_H3_quad(e) / X_H3_closed(e) - 1.0) for e in (0.0033, 0.005, 0.01, eMW["canonical"], eMW["alt"], 0.02, 0.03, 0.05))
    control("K4", k4 <= 1e-10, worst_rel=k4)
    kp = {}; okp = True
    for f in A0:
        c = cells[f][1]; planted = Q_gauss(c["x_ta"], eN_of(0.015)); es = e_star_cell(c["x_ta"], planted)
        kp[f] = dict(x_ta=c["x_ta"], planted_supply=planted, e_star=es); okp &= es is not None and abs(es - 0.015) <= 1e-6
    control("KP", okp, e_star_canonical=kp["canonical"]["e_star"], e_star_alt=kp["alt"]["e_star"]); ctl["KP"]["rows"] = kp
    conv = max(abs(Q_gauss(c["x_ta"], eN_of(e), 400) / Q_gauss(c["x_ta"], eN_of(e), 200) - 1.0) for f in A0 for c in cells[f] for e in prim[f])
    lit = max(abs(Q_mu(c["x_ta"], eN_of(e)) / Q_gauss(c["x_ta"], eN_of(e)) - 1.0) for f in A0 for c in cells[f] for e in prim[f])
    say(f"  information: node doubling changes Q at the cells by <= {conv:.2e}; the literal mu quadrature (400 graded panels x 64 nodes) differs by <= {lit:.2e}")

    say("\nINFORMATION: saturated totals (whole halo, x -> infinity)")
    info = {"X_tot": {}, "X_H3": {}}
    fields_all = sorted(set(INFO_FIELDS + PRIMARY_FIXED + (eMW["canonical"], eMW["alt"])))
    for e in fields_all:
        info["X_tot"][f"{e:.6f}"] = Xtot(e); info["X_H3"][f"{e:.6f}"] = X_H3_closed(e)
        say(f"  e = {e:.6f}: X_tot = {Xtot(e):9.4f} M_b   X_H3 = {X_H3_closed(e):9.4f} M_b")
    info["e_star_sat"] = {f: e_star_sat(XS[f], Xtot) for f in A0}; info["e_star_sat_H3"] = {f: e_star_sat(XS[f], X_H3_closed) for f in A0}
    say(f"  saturated e* (X_tot = X_s): {info['e_star_sat']['canonical']:.6f} (canonical) / {info['e_star_sat']['alt']:.6f} (alt)")
    say(f"  saturated e* under H3's form: {info['e_star_sat_H3']['canonical']:.6f} (canonical) / {info['e_star_sat_H3']['alt']:.6f} (alt)")

    out = {}; words = {}
    for f in A0:
        say(f"\n[{f}]  supply X_s = {XS[f]} M_b; primary fields 0.01, e_MW = {eMW[f]:.6f}, 0.02")
        say("   z   k  logMb     x_ta    Q(e=0)  | Q(0.01) Q(e_MW) Q(0.02) | MET        |   e*      | B+(0.02) B-(0.02) negfrac | info Q at 0.0033 0.005 0.03 0.05")
        rows = []
        for c in cells[f]:
            x = c["x_ta"]; q = [Q_gauss(x, eN_of(e)) for e in prim[f]]; met = [bool(v <= XS[f]) for v in q]
            es = e_star_cell(x, XS[f])
            if (x, 0.02) not in VOL: VOL[(x, 0.02)] = volume(x, eN_of(0.02))
            bp, bm = VOL[(x, 0.02)]; nf = neg_fraction(x, eN_of(0.02)); qi = [Q_gauss(x, eN_of(e)) for e in INFO_FIELDS]
            lob = {}
            for lab, e in zip(plab, prim[f]):
                if (x, e) not in VOL: VOL[(x, e)] = volume(x, eN_of(e))
                lob[lab] = dict(B_plus=VOL[(x, e)][0], B_minus=VOL[(x, e)][1], neg_fraction_outer_shell=neg_fraction(x, eN_of(e)))
            rows.append(dict(z=c["z"], k=c["k"], logMb=c["logMb"], x_ta=x, Q_isolated=X_iso(x), Q=dict(zip(plab, q)), met=dict(zip(plab, met)),
                             e_star=es, B_plus_002=bp, B_minus_002=bm, neg_fraction_002=nf, Bplus_le_supply_002=bool(bp <= XS[f]),
                             Q_info=dict(zip((str(e) for e in INFO_FIELDS), qi)), lobes=lob))
            say(f"  {c['z']:.1f}  {c['k']}  {c['logMb']:5.2f}  {x:8.3f}  {X_iso(x):7.2f}  | {q[0]:7.3f} {q[1]:7.3f} {q[2]:7.3f} | {' '.join('MET' if m else 'no ' for m in met)} | "
                + (f"{es:.6f}" if es is not None else "  none  ") + f"  | {bp:7.3f}  {bm:8.3f}  {nf:.4f}  | " + " ".join(f"{v:7.3f}" for v in qi))
        counts = {lab: sum(1 for r in rows if r["met"][lab]) for lab in plab}
        if all(v == 0 for v in counts.values()): w1 = "SUPPLY WALL STANDS IN THE ACTUAL FIELD"
        elif all(v == 12 for v in counts.values()): w1 = "SUPPLY WALL REMOVED IN THE ACTUAL FIELD"
        else: w1 = "SUPPLY WALL DEPENDS ON THE FIELD"
        met02 = [r for r in rows if r["met"]["0.02"]]
        if not met02: w2 = "NOT APPLICABLE"
        elif all(r["Bplus_le_supply_002"] for r in met02): w2 = "NON-NEGATIVE BUDGET MET"
        else: w2 = "NEEDS NEGATIVE LOBES"
        es_all = [r["e_star"] for r in rows if r["e_star"] is not None]
        say(f"  cells MET of 12: {counts['0.01']} at 0.01, {counts['e_MW']} at e_MW, {counts['0.02']} at 0.02;  e* over the cells: {min(es_all):.6f} to {max(es_all):.6f}")
        say(f"  B+(<x_ta; 0.02) over the cells: {min(r['B_plus_002'] for r in rows):.3f} to {max(r['B_plus_002'] for r in rows):.3f} M_b "
            f"({sum(1 for r in met02 if not r['Bplus_le_supply_002'])} of {len(met02)} MET cells above the supply)")
        say(f"  reading: W1 = {w1};  W2 = {w2}")
        out[f] = dict(a0=A0[f], X_s=XS[f], e_MW=eMW[f], cells=rows, counts_met=counts, e_star_range=[min(es_all), max(es_all)] if es_all else None,
                      W1_reading=w1, W2_reading=w2)
        words[f] = dict(W1=w1 if not failed else "NOT EVALUABLE", W2=w2 if not failed else "NOT EVALUABLE", W1_reading=w1, W2_reading=w2)
    say("\nWORDS" + (" (MUTATE: K0b pins the actual-field reading and is expected to fail here; the readings are what the mutation changes)" if MUT else ""))
    say(f"  controls failed: {failed if failed else 'none'}")
    for f in A0: say(f"  [{f}] W1: {words[f]['W1']}   W2: {words[f]['W2']}" + (f"   (readings: {words[f]['W1_reading']}; {words[f]['W2_reading']})" if failed else ""))
    say("  G0b stays FAILS. This lane tests route C2 only; delivery (route C3) is not touched.")
    say(f"seconds: {time.time() - T0:.1f}")
    J = dict(lane="SWE1", mutate=MUT, criteria_sha256=sha, units="a0, r_M, M_b", law="nu(y) = 1/2 + sqrt(1/4 + 1/y)", e_N="e" if MUT else "e^2/(1+e)",
             footings=out, info=info, controls=ctl, failed=failed, words=words, seconds=time.time() - T0, log=LOG)
    json.dump(J, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n")

if __name__ == "__main__":
    main()
