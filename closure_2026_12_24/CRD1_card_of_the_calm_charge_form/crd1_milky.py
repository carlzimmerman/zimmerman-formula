#!/usr/bin/env python3
"""CRD1, the Milky Way (gates G12 and G16) and the numbers near the Sun (G1, G3, G6), from the fields of crd1_field.py. Writes crd1_milky.out, crd1_milky.json and the pulsar file for crd1_card.py.
  python3 -B crd1_milky.py
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import csv, io, contextlib, json, math, os, shutil, sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
sys.argv = [sys.argv[0], "x"]; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "crd1_field.py")).read().split("if __name__")[0])
LOG, J, OK = [], {}, []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok, t=""): OK.append(bool(ok)); P("  %s  %s%s" % ("PASS" if ok else "FAIL", n, ": " + t if t else ""))
A0 = {f: FB.A0_SI[f] for f in FT}; R0, KPC, G, ACC = FB.R0, 3.0857e19, FB.G, FB.ACC; F = {}
class Field:
    def __init__(s, foot, m, eps):
        d = np.load(os.path.join(OUT, "field_%s_%s_%g.npz" % (foot, m.replace("/", "h"), eps))); s.d = {k: d[k] for k in d.files}; R, z = s.d["R"], s.d["z"]; Rm, zm = np.r_[-R[0], R], np.r_[-z[0], z]
        s.gR = RGI((Rm, zm), np.block([[-s.d["gR"][:1, :1], -s.d["gR"][:1]], [s.d["gR"][:, :1], s.d["gR"]]]) * ACC, bounds_error=False); s.gz = RGI((Rm, zm), np.block([[-s.d["gz"][:1, :1], s.d["gz"][:1]], [-s.d["gz"][:, :1], s.d["gz"]]]) * ACC, bounds_error=False)
    def g(s, R, z): R, z = np.broadcast_arrays(np.asarray(R, float), np.asarray(z, float)); p = np.stack([R, np.abs(z)], -1); return s.gR(p), s.gz(p) * np.sign(z)
    def V(s, R): return np.sqrt(-s.g(R, 0.)[0] * np.asarray(R, float) * KPC) / 1e3
    def K(s, z, R=R0): return -s.g(R, z)[1] / FB.KZ_UNIT
def fld(*k):
    if k not in F: F[k] = Field(*k)
    return F[k]
law = lambda gN, a0, eps=0.: (lambda b: .5 * (b + np.sqrt(b * b + 4 * (1 - eps) * gN * a0)) / (1 - eps))(gN + eps * a0) if eps else FB.law_g(gN, a0)      # g_N = g^2/(a0+g) - eps g
# ---------------------------------------------------------------- known answers
P("== Known answers of the field =="); PS = {f: np.load(p) for f in () for p in ()}
T = load("psr1_eval", os.path.join(PSR, "psr1_eval.py")).load_fields(REPO); w = []
for f in FT:
    for m in ROWS:
        t, q = T["L_%s__%s" % (f, m)], fld(f, m, 0.0); R = np.array([2., 5., 8.122, 12., 16.]); v = np.sqrt(np.abs(t["iR"](np.column_stack([R, 0 * R]))) * R * KPC) / 1e3; k = float(abs(t["iz"](np.array([[R0, 1.1]]))[0]) / FB.KZ_UNIT); w += [*np.abs(q.V(R) / v - 1), abs(q.K(1.1) / k - 1)]
check("1 PSR1's stored exact field comes back at eps 0, speeds and pull above the disc (0.2 per cent)", max(w) < 2e-3, "largest difference %.3f per cent" % (100 * max(w)))
w = []
for f in FT:
    R = np.array([1., 3., 8., 20., 50.]); gN = G * 5e10 * R / (R * R + 1.5 ** 2) ** 1.5 * ACC; w += [*np.abs(fld(f, "ball", .003).V(R) / np.sqrt(law(gN, A0[f], .003) * R * KPC) * 1e3 - 1)]
check("2 a ball gives g_N = g^2/(a0+g) - eps g (1 per cent in speed)", max(w) < .01, "largest difference %.2f per cent" % (100 * max(w)))
neg = {}
for f in FT:
    for m in (*ROWS, "s1"):
        d = fld(f, m, .003).d; i = (np.hypot(*np.meshgrid(d["R"], d["z"], indexing="ij")) < 60) & (np.arange(len(d["R"]))[:, None] > 1); c = (d["cold"] * d["vol"])[i]; neg[f + " " + m] = [float(-c[c < 0].sum() / c[c > 0].sum())]
check("3 the cold density left over is nowhere negative inside 60 kpc", max(v[0] for v in neg.values()) < 1e-3, "largest negative share %.1e" % max(v[0] for v in neg.values()))
# ---------------------------------------------------------------- the Milky Way
P("\n== The Milky Way in the calm-charge form (sealed baryons, five weights; four star-count rows), canonical and alt apart ==")
SE = json.load(open(os.path.join(REPO, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json"))); BAND = {}
for f in FT:
    for e in (.003, 0.):
        v = {r: [float(fld(f, m, e).V(x)) for m in WT] for r, x in (("Sun", R0), ("20", 20.), ("50", 50.))}; BAND["%s|%g" % (f, e)] = {r: [min(x), max(x)] for r, x in v.items()}
        if e: P("  %-9s speeds, km/s: at the Sun %.1f to %.1f, at 20 kpc %.1f to %.1f, at 50 kpc %.1f to %.1f   (form B, round: %s)" % (f, *BAND["%s|%g" % (f, e)]["Sun"], *BAND["%s|%g" % (f, e)]["20"], *BAND["%s|%g" % (f, e)]["50"], dict(canonical="217.6 to 234.7, 193.9 to 204.8, 176.1 to 184.5", alt="222.9 to 240.0, 200.9 to 212.0, 183.8 to 192.4")[f]))
near = {}
for f in FT:
    kz = [float(fld(f, m, .003).K(1.1)) for m in ROWS]; vs = [float(fld(f, m, .003).V(R0)) for m in ROWS]; d = fld(f, "s1", .003).d; i = np.argmin(abs(d["R"] - R0)); c, o, z = d["cold"][i], d["ordinary"][i], d["z"]; dz = d["vol"][i] / (d["R"][i] * np.gradient(d["R"])[i]); S = lambda q, h: float(2 * (q * dz)[z < h].sum()) / 1e6
    near[f] = dict(kz=kz, vsun=vs, cold0=float(c[z < .05].mean()) / 1e9, ordinary0=float(o[z < .05].mean()) / 1e9, sheet=[S(c, 1.1), S(o, 1.1)], far=float(c[(z > 2) & (z < 3)].mean()) / 1e9)
    P("  %-9s pull above the disc at 1.1 kpc, four star-count rows: %s against 66.4 +- 2.2 (nearest %.1f errors off); their speed at the Sun %s km/s" % (f, ", ".join("%.1f" % x for x in kz), min(abs(x - 66.4) for x in kz) / 2.2, ", ".join("%.0f" % x for x in vs)))
    P("            cold density in the plane at the Sun %.4f Msun/pc^3 beside %.4f of ordinary matter; 2 to 3 kpc up %.4f; within 1.1 kpc of the plane %.0f of cold beside %.0f of ordinary Msun/pc^2" % (near[f]["cold0"], near[f]["ordinary0"], near[f]["far"], *near[f]["sheet"]))
# ---------------------------------------------------------------- G12 by the gate's own rule
P("\n== G12 by the gate's own rule (21 December b): published DR4 measurements decide ==")
M = os.path.join(REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore"); sys.path.insert(0, M); src = open(os.path.join(M, "g12_rule.py")).read(); NS = {"__name__": "g12", "__file__": os.path.join(M, "g12_rule.py")}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src.split("if __name__")[0], "g12_rule", "exec"), NS)
S = NS["S"]; keep = json.dumps(S.d)
def put_in(kind):
    """the in-plane model under the name RMv: "B" the sealed round one, "calm" the exact field, "bare" ordinary matter alone"""
    S.d = json.loads(keep)
    if kind == "B": return
    for f in FT:
        cur = []
        for v, m in zip(("B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+"), WT):
            q = fld(f, m, .003) if kind == "calm" else fld("newton", m, 0.0); p = S.d["predictions"][f]["RMv"][v]; p["P2"]["Vc"] = q.V(S.R2).tolist(); p["P5"]["Vc"] = q.V(S.R5).tolist(); cur.append(q)
        for k, b in S.d["bands"][f]["RMv"].items():
            if k == "P2_Vc_R0": b["at_s"] = [float(q.V(R0)) for q in cur]
            elif k == "P2_V20": b["at_s"] = [float(q.V(20.)) for q in cur]
            elif k == "P5_V50": b["at_s"] = [float(q.V(50.)) for q in cur]
            elif "slope" in k: lo, hi = (float(x) for x in k.split("_")[-2:]); R = np.linspace(lo, hi, 60); b["at_s"] = [float(np.polyfit(np.log(R), np.log(q.V(R)), 1)[0]) for q in cur]
PUB = NS["published"]() if "published" in NS else None; MW = NS["MW"]; H = NS["H"]; LF = NS["LF"]
VOTE = (("Monari, one radius", "P2_Vc_R0", 230.8, 1.1, 3.0), ("Khoperskov", "P2_Vc_R0", 236.8, 2.1, 0.), ("Monari, one radius", "P2_V20", 217.9, 2.8, 3.0), ("Dillamore", "P2_V20", 214.9, 3.5, 0.), ("Brooks", "P5_V50", 169.5, 3.0, 0.))
def word12(kind):
    put_in(kind); o = {}
    for f in FT:
        rows = {}
        for who, q, v, s, y in VOTE:
            for tag, e in (("", s), (" with its systematic error", math.hypot(s, y))):
                if tag and not y: continue
                dF = MW.dist(v, e, *S.band("RMv", f, q)[:2]); dH = MW.dist(v, e, *H.band(dict(LF.SCAL)[q])) if q in dict(LF.SCAL) else None; rows.setdefault(q, []).append((who + tag, round(float(dF), 2), None if dH is None else round(float(dH), 2), LF.scalar_label(dF, dH) if dH is not None else ("EXCLUDED" if dF >= 3 else "not excluded")))
        ag = {q: all(("PREDICTED HALO PREFERRED" in x[3] or x[3].startswith(("EXCLUDED", "BOTH"))) for x in r) for q, r in rows.items()}; o[f] = dict(word="FAILS" if any(ag.values()) else "NOT DECIDED", rows=rows, against=ag)
    return o
W = {k: word12(k) for k in ("B", "calm", "bare")}; put_in("B")
for k, t in (("calm", "calm-charge form"), ("B", "form B, round, as sealed"), ("bare", "ordinary matter alone (sabotage)")):
    for f in FT: P("  %-34s %-9s -> %s; %s" % (t, f, W[k][f]["word"], "; ".join("%s: %s" % (q, ", ".join("%s %.1f errors (halo %s) %s" % x for x in r)) for q, r in W[k][f]["rows"].items())))
check("4a form B's official words come back (canonical NOT DECIDED, alt FAILS by Brooks alone)", W["B"]["canonical"]["word"] == "NOT DECIDED" and W["B"]["alt"]["word"] == "FAILS" and [q for q, a in W["B"]["alt"]["against"].items() if a] == ["P5_V50"])
check("5a sabotage: ordinary matter alone fails G12 on both", all(W["bare"][f]["word"] == "FAILS" for f in FT))
# ---------------------------------------------------------------- G16: the pulsars against this field, through RKZ2's own block
P("\n== G16: pulsars against the exact field, through RKZ2's own program ==")
def pulsar_file(eps):
    w = os.path.join(OUT, "pulsars_%g" % eps); os.makedirs(w, exist_ok=True)
    for n in ("psr1_positions.csv", "psr1_measured.csv"): shutil.copyfile(os.path.join(PSR, n), os.path.join(w, n))
    pos = {(r["compilation"], r["name"]): r for r in csv.DictReader(open(os.path.join(PSR, "psr1_positions.csv"))) if r["kept"] == "1"}; rd = list(csv.DictReader(open(os.path.join(PSR, "psr1_predictions.csv")))); dev = []
    for r in rd:
        if not r["table"].startswith("L_") or r["table"].split("__")[1] not in ROWS: continue
        f, m = r["table"][2:].split("__"); q = pos.get((r["compilation"], r["name"]))
        if q is None: continue
        l, b = math.radians(float(q["l_deg"])), math.radians(float(q["b_deg"])); n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)]); s = np.array([R0, 0., 0.]); fl = fld(f, m, eps)
        def g3(x): R = math.hypot(x[0], x[1]); a, c = fl.g(R, x[2]); return np.array([float(a) * x[0] / R, float(a) * x[1] / R, float(c) if x[2] else 0.])
        v = float((g3(s + float(q["d_kpc"]) * n) - g3(s)) @ n); dev.append(abs(v - float(r["dalos_m_s2"])) / float(q["sigma_m_s2"])); r["dalos_m_s2"] = repr(v)
    with open(os.path.join(w, "psr1_predictions.csv"), "w", newline="") as h: c = csv.DictWriter(h, rd[0].keys()); c.writeheader(); c.writerows(rd)
    K = load("rkz2_%g" % eps, os.path.join(REPO, "closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2.py"), ["rkz2.py", REPO, "pulsars"]); K.PSR = K.HERE = w
    with contextlib.redirect_stdout(io.StringIO()): K.pulsars()
    return json.load(open(os.path.join(w, "rkz2_pulsars.json"))), max(dev)
for e in (0.0, .003):
    j, dv = pulsar_file(e)
    if e == 0: check("1b PSR1's own pulsar numbers come back at eps 0 (0.1 of an error at every pulsar)", dv < .1, "largest difference %.3f of an error" % dv)
    for f in FT: P("  eps %-5g %-9s errors from the exact field, four star-count rows: %s" % (e, f, "; ".join("%s %s" % (c, ", ".join("%.1f" % (abs(1 - j["%s|%s|%s" % (c, f, m)]["line"]["exact field"][0]) / j["%s|%s|%s" % (c, f, m)]["line"]["exact field"][1]) for m in ROWS)) for c in ("Moran2024", "Donlon2024"))))
g = [l.strip() for l in open(os.path.join(PSR, "psr1_grade_real.out")) if "PREFERRED" in l and "min" in l][:2]; P("  PSR1's frozen grade of this field: " + " | ".join(g))
# ---------------------------------------------------------------- near the Sun
P("\n== G1, G3, G6, G9: near the Sun and in star clusters =="); MS, AU, YR = 1.989e30, 1.496e11, 3.156e7
for f in FT:
    rho = near[f]["cold0"] * MS / (3.0857e16) ** 3; GN = 6.674e-11; tide = 4 * math.pi * GN * rho; pull = {k: 4 * math.pi / 3 * GN * rho * r * AU for k, r in (("Mars", 1.524), ("Saturn", 9.58))}; v = 230e3; wake = 4 * math.pi * GN ** 2 * MS * rho * 20 / v ** 2; foc = math.sqrt(2 * GN * MS / (9.58 * AU)) / v
    P("  %-9s cold density %.1e kg/m^3: tide %.1e s^-2 (limit 5.2e-27), pull at Mars %.1e, Saturn %.1e m/s^2 (limits 1.4e-15, 7.0e-15); drag on the Sun %.1e m/s^2; a stream of 230 km/s is bent by %.3f rad at Saturn's orbit, too little to pile up" % (f, rho, tide, pull["Mars"], pull["Saturn"], wake, foc ** 2)); near[f].update(tide=tide, pull=pull, drag=wake); check("G1, G3 [%s] at least 100 times below every limit" % f, tide < 5.2e-29 and pull["Mars"] < 1.4e-17 and pull["Saturn"] < 7e-17)
    a0 = A0[f]; M, r = 6e10, 80.; gc = law(G * M / r ** 2 * ACC, a0, .003) - G * M / r ** 2 * ACC; rc = gc / (4 * math.pi * GN * r * KPC) * (3.0857e16) ** 3 / MS; m30 = 4 * math.pi / 3 * 30 ** 3 * rc; near[f]["cluster"] = m30; P("            a star cluster 80 kpc out holds %.0f Msun of the halo's charge inside 30 pc beside 1e4 or more of stars: speed up by %.2f per cent; crossing at 100 km/s the charge falls %.2f pc towards it, no time to gather" % (m30, 50 * m30 / 1e4, .5 * a0 * (60 * 3.0857e16 / 1e5) ** 2 / 3.0857e16))
json.dump(dict(band=BAND, near=near, g12=W, negative=neg), open(os.path.join(HERE, "crd1_milky.json"), "w"), indent=1); P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); open(os.path.join(HERE, "crd1_milky.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if all(OK) else 1)
