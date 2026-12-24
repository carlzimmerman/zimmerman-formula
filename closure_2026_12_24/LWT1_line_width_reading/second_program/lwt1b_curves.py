"""LWT1, second program: the line builder tried on galaxies whose rotation is measured (SPARC, Apertif) and that also have a FASHI width.
python3 -B lwt1b_curves.py      No disc of the groups E, L, O, S is touched (these galaxies are GSH1's calibrating ones and are left out there).
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, csv, re, json, math
sys.dont_write_bytecode = True
import lwt1b_lib as B
import numpy as np
from scipy.spatial import cKDTree

L10 = B.L10
key = lambda s: re.sub(r"^([A-Z]+)0*", r"\1", s.upper().replace(" ", "").replace("-", ""))
num = lambda s: float(s) if s.strip() not in ("", "NaN", "---") else float("nan")
xyz = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], 1)
XQ = (np.arange(300) + 0.5) * 2.4 / 300                      # radii over the hydrogen radius for the measured curves


def tsv(name):
    L = [l.rstrip("\n").split("\t") for l in open(os.path.join(B.EXT, "apf1_apertif", name + ".tsv")) if not l.startswith("#") and l.strip()]
    h = [c.strip() for c in L[0]]
    return [dict(zip(h, [c.strip() for c in r])) for r in L[3:]]


def sparc():
    M = {}
    for l in open(os.path.join(B.SPARC, "SPARC_Lelli2016c.mrt")):
        q = l.split()
        if len(q) >= 18 and q[0] not in M:
            try: M[q[0]] = dict(D=float(q[2]), inc=float(q[5]), L=float(q[7]) * 1e9, Rd=float(q[11]), MHI=float(q[13]) * 1e9, Q=int(q[17]))
            except ValueError: pass
    return M


def collect():
    F = np.load(os.path.join(B.EXT, "gsh1", "fashi.npz"), allow_pickle=True)
    F = {k: F[k] for k in F.files}
    A = np.load(os.path.join(B.EXT, "car1", "atlas.npz"))
    row = {int(s): k for k, s in enumerate(F["sga"])}
    M = sparc()
    names = {key(n): n for n in M}
    C = []
    with open(os.path.join(B.EXT, "dtf1_desi_tf", "sga.csv")) as h:
        for j, x in enumerate(csv.DictReader(h)):
            n = names.get(key(x["galaxy"])) if x["galaxy"] else None
            if n is None or j not in row: continue
            m = M[n]
            f = os.path.join(B.SPARC, "sparc_data", n + "_rotmod.dat")
            if m["Q"] > 2 or not 40 <= m["inc"] <= 90 or not os.path.exists(f) or m["MHI"] <= 0: continue
            d = np.loadtxt(f, ndmin=2)
            d = d[d[:, 1] > 0]
            st = 0.5 * d[:, 4] * abs(d[:, 4]) + 0.7 * d[:, 5] * abs(d[:, 5])
            gs = d[:, 3] * abs(d[:, 3])
            C.append(dict(n=n, src="S", k=row[j], r=d[:, 0], V=d[:, 1], inc=m["inc"], ms=L10(0.5 * m["L"]), mg=L10(1.33 * m["MHI"]), D=m["D"], bar=np.maximum(st + gs, 1.0), lre_own=L10(1.67835 * m["Rd"]) if m["Rd"] > 0 else np.nan, st=st))
    gal = {g["AWES"]: g for g in tsv("galaxies")}
    kin, den = {}, {}
    for q in tsv("kinem"): kin.setdefault(q["AWES"], []).append((num(q["rad-kpc"]), num(q["Vcirc"])))
    for q in tsv("density"): den.setdefault(q["AWES"], []).append((num(q["rad-kpc"]), num(q["SigmaHI"])))
    J = json.load(open(os.path.join(B.EXT, "dsc1_cache", "apertif_1.0000.json")))
    T = cKDTree(xyz(F["ra"], F["dec"]))
    for j, n in enumerate(J["n"]):
        g = gal[n]
        s, k = T.query(xyz(np.array([num(g["RAJ2000"])]), np.array([num(g["DEJ2000"])])))
        k = int(k[0])
        if s[0] > math.radians(60 / 3600) or abs(F["cz"][k] - num(g["Vsyskin"])) > 150 or J["Ms"][j] < 10 ** 6.5: continue
        r = np.array(sorted(kin[n]))
        r = r[np.isfinite(r).all(1) & (r[:, 1] > 0)]
        p = np.array(den[n])
        C.append(dict(n=n, src="P", k=k, r=r[:, 0], V=r[:, 1], inc=J["inc"][j], ms=L10(J["Ms"][j]), mg=L10(J["Mg"][j]), D=num(g["Dcf4-1"]), bar=None, lre_own=np.nan, st=None, prof=p[np.isfinite(p).all(1)]))
    for c in C:
        k = c["k"]
        c.update(W=F["W"][k], eW=F["eW"][k], snr=F["snr"][k], ia=float(B.tilt(F["sba"][k])), n_s=float(np.clip(np.nan_to_num(A["n"][F["sga"][k]], nan=1.1), 0.5, 6)), lre=float(L10(F["a50"][k] / 206265 * c["D"] * 1e3 * B.RE_K)))
        if c["src"] == "P" and not np.isfinite(c["lre"]): c["lre"] = float(L10(F["a50"][k] / 206265 * F["D"][k] * 1e3 * B.RE_K))
    return [c for c in C if c["W"] / c["eW"] > 8 and np.isfinite(c["lre"]) and np.isfinite(c["ms"])]


def both():
    """SPARC galaxies found in the atlas by name, whether or not they have a width"""
    A = np.load(os.path.join(B.EXT, "car1", "atlas.npz"))
    M = sparc()
    names = {key(n): n for n in M}
    P = []
    with open(os.path.join(B.EXT, "dtf1_desi_tf", "sga.csv")) as h:
        for j, x in enumerate(csv.DictReader(h)):
            n = names.get(key(x["galaxy"])) if x["galaxy"] else None
            if n is None: continue
            f = os.path.join(B.SPARC, "sparc_data", n + "_rotmod.dat")
            if not os.path.exists(f) or M[n]["MHI"] <= 0 or not A["a50"][j] > 0 or not A["ba"][j] > 0.17: continue
            P.append((M[n], np.loadtxt(f, ndmin=2), float(L10(A["a50"][j] / 206265 * M[n]["D"] * 1e3 * B.RE_K)), float(np.clip(np.nan_to_num(A["n"][j], nan=1.1), 0.5, 6))))
    return P


def curve(c, a0):
    """measured speeds at the radii XQ x R_H: inside the first point and beyond the last one the law's own shape is hung on them"""
    RH = 10 ** (0.506 * (c["mg"] - L10(1.33)) - 3.293) / 2
    r = XQ * RH
    vl, bl = lawcurve(c, a0, r, RH)
    v0, vN = np.interp(c["r"][0], r, vl), np.interp(c["r"][-1], r, vl)
    V = np.interp(r, c["r"], c["V"])
    V = np.where(r < c["r"][0], c["V"][0] * vl / v0, V)
    return np.where(r > c["r"][-1], c["V"][-1], V), vl, r, float(vN)


def lawcurve(c, a0, r, RH):
    T = B.tables()
    if c["bar"] is not None:            # SPARC's own matter
        b = np.interp(r, np.r_[0, c["r"]], np.r_[0, c["bar"]])
        b = np.where(r > c["r"][-1], c["bar"][-1] * c["r"][-1] / r, b)
    else:
        b = layout(c, c["lre"], c["n_s"], r, RH)
    b = np.maximum(b, 1.0)
    return B.law(b, r, a0), b


def layout(c, lre, n, r, RH):
    T = B.tables()
    return B.G * 10 ** c["ms"] / 10 ** lre * T.star_v2(np.array([min(n, 1.0)]), (r / 10 ** lre)[None])[0] + B.G * 10 ** c["mg"] / RH * np.interp(r / RH, B.GX, T.gas["half"][0])


def fit(y, x, m, rng=None, n=200, c0=4.685):
    """biweight slope of y on x with a level that is a square curve in ordinary mass; error by redraws"""
    def one(i):
        X = np.stack([x[i], np.ones(len(i)), m[i], m[i] ** 2], 1); Y = y[i]; w = np.ones(len(i))
        for it in range(30):
            q = np.linalg.solve((X.T * w) @ X + 1e-9 * np.eye(4), (X.T * w) @ Y); r = Y - X @ q; s = 1.4826 * np.median(abs(r)) + 1e-9
            w = 1 / np.maximum(abs(r), .3 * s) if it < 5 else np.clip(1 - (r / c0 / s) ** 2, 0, 1) ** 2
        return q[0]
    k = np.flatnonzero(np.isfinite(y)); b = one(k)
    rng = rng or np.random.default_rng(5)
    return float(b), float(np.std([one(rng.choice(k, len(k))) for _ in range(n)]))


def main():
    S = B.Out()
    C = collect()
    get = lambda q: np.array([c[q] for c in C], float)
    src = np.array([c["src"] for c in C])
    inc, ia, W = get("inc"), get("ia"), get("W")
    ms, mg = get("ms"), get("mg")
    x, mb = B.share(ms, mg), B.tot(ms, mg)
    big = np.array([10 ** (0.506 * (c["mg"] - L10(1.33)) - 3.293) / c["D"] / 1e3 * 206265 / 60 for c in C])     # hydrogen width on the sky, arcmin
    S(f"galaxies with a measured curve and a FASHI width: {len(C)} (SPARC {(src == 'S').sum()}, Apertif {(src == 'P').sum()}); masses 10^{mb.min():.1f} to 10^{mb.max():.1f}; gas share spread {np.std(x):.2f} dex")
    R = {}
    T = B.tables()
    w1 = B.gas_sigma("half")(XQ) * XQ
    for ft, a0 in B.A0.items():
        Wm, Wl, Vl, Vm, half = [], [], [], [], []
        for c in C:
            V, vl, r, vN = curve(c, a0)
            w = w1 / w1.sum()
            if c["src"] == "P" and len(c["prof"]) >= 3:                       # Apertif's own hydrogen where it was measured, my layout beyond
                RH = r[0] / XQ[0]
                p = c["prof"]
                s = np.interp(r, p[:, 0], p[:, 1])
                t = B.gas_sigma("half")(XQ)
                s = np.where(r > p[-1, 0], p[-1, 1] * t / np.interp(p[-1, 0] / RH, XQ, t), s)
                w = s * XQ / (s * XQ).sum()
            si = np.array([math.sin(math.radians(c["inc"]))])
            Wm.append(B.width(V[None], si, weight=w[None])[0])
            Wl.append(B.width(vl[None], si, weight=w[None])[0])
            Vl.append(vN)
            Vm.append(np.median(c["V"][-min(3, len(c["V"])):]) if c["src"] == "S" else c["V"][-1])
        Wm, Wl, Vl, Vm = map(np.array, (Wm, Wl, Vl, Vm))
        for lab, k in (("all, tilt over 40", (inc >= 40)), ("masses over 10^9", (inc >= 40) & (mb > 9)), ("the same, picture and gas tilt within 10 degrees", (inc >= 45) & (mb > 9) & (abs(inc - ia) < 10)), ("SPARC", (mb > 9) & (src == "S")), ("Apertif", (inc >= 40) & (mb > 9) & (src == "P")), ("hydrogen wider than 3 arcmin", (inc >= 40) & (mb > 9) & (big > 3)), ("narrower", (inc >= 40) & (mb > 9) & (big <= 3))):
            if k.sum() < 25: continue
            a = fit(L10(W / Wm)[k], x[k], mb[k] - 10)
            e = fit(L10(Vm / Vl)[k], x[k], mb[k] - 10)
            b = fit(L10(W / Wl)[k], x[k], mb[k] - 10)
            d = fit((L10(Vm / Vl) - L10(W / Wl))[k], x[k], mb[k] - 10)
            m = fit(L10(Wm / Wl)[k], x[k], mb[k] - 10)
            u = fit(L10(Vm * 2 * np.sin(np.radians(inc)) / W)[k], x[k], mb[k] - 10)
            R[lab + "|" + ft] = dict(n=int(k.sum()), builder=a, edge=e, width=b, edge_less_width=d, built_from_curve=m, plain=u, builder_level=float(np.median(L10(W / Wm)[k])), scatter=float(1.4826 * np.median(abs(L10(W / Wm)[k] - np.median(L10(W / Wm)[k])))))
            q = R[lab + "|" + ft]
            S(f"[{ft}] {lab} (n {q['n']})")
            if ft == "canonical": S(f"    builder: width seen over width built from the measured curve: level {q['builder_level']:+.3f}, scatter {q['scatter']:.3f}, lean on gas share {a[0]:+.3f} +- {a[1]:.3f};  last speed over half the width, no model: lean {u[0]:+.3f} +- {u[1]:.3f}")
            S(f"    against the law, lean on gas share: last speed {e[0]:+.3f} +- {e[1]:.3f}; width seen over the law's built width {b[0]:+.3f} +- {b[1]:.3f}; width built from the measured curve over the law's {m[0]:+.3f} +- {m[1]:.3f}; last speed less width {d[0]:+.3f} +- {d[1]:.3f}")
    # star sizes and shapes from the picture against SPARC's own star curves, all SPARC galaxies in the atlas, no width seen enters
    P = both()
    w = w1 / w1.sum()
    for lab, cap in (("light profiles steeper than n = 1 laid out as n = 1 (used)", 1.0), ("round bulges for steep profiles", 6.0)):
        out, xs, ms_, ns = [], [], [], []
        for m, d, lre, n in P:
            RH = 10 ** (0.506 * L10(m["MHI"]) - 3.293) / 2
            r = XQ * RH
            mg, ms1 = L10(1.33 * m["MHI"]), L10(0.5 * m["L"])
            gasv = B.G * 10 ** mg / RH * np.interp(XQ, B.GX, T.gas["half"][0])
            st = 0.5 * d[:, 4] * abs(d[:, 4]) + 0.7 * d[:, 5] * abs(d[:, 5])
            s = np.interp(r, np.r_[0, d[:, 0]], np.r_[0, st])
            s = np.where(r > d[-1, 0], st[-1] * d[-1, 0] / r, s)
            mine = B.G * 10 ** ms1 / 10 ** lre * T.star_v2(np.array([min(n, cap)]), (r / 10 ** lre)[None])[0]
            a, b = (B.width(B.law(np.maximum(v + gasv, 1.0), r, B.A0["canonical"])[None], np.array([0.9]), weight=w[None])[0] for v in (s, mine))
            out.append(L10(a / b)); xs.append(float(B.share(ms1, mg))); ms_.append(float(B.tot(ms1, mg))); ns.append(n)
        out, xs, ms_, ns = map(np.array, (out, xs, ms_, ns))
        k = ms_ > 9
        a = fit(out[k], xs[k], ms_[k] - 10)
        R["star layouts, " + lab] = dict(n=int(k.sum()), level=float(np.median(out[k])), scatter=float(1.4826 * np.median(abs(out[k] - np.median(out[k])))), lean=a)
        q = R["star layouts, " + lab]
        S(f"star layouts, {lab}: width built on SPARC's own star curve over the one from the picture (n {q['n']}): level {q['level']:+.3f}, scatter {q['scatter']:.3f}, lean {a[0]:+.4f} +- {a[1]:.4f}; by light index under 0.9, 0.9 to 1.3, 1.3 to 2, over 2: " + " ".join(f"{np.median(out[k & (ns >= u) & (ns < v)]):+.3f}" for u, v in ((0, .9), (.9, 1.3), (1.3, 2), (2, 9))))
    k = (inc >= 40) & (mb > 9) & (ia > 35) & (ia < 80)
    si = L10(np.sin(np.radians(ia)) / np.sin(np.radians(inc)))
    a = fit(si[k], x[k], mb[k] - 10)
    R["tilt"] = dict(n=int(k.sum()), lean=a)
    S(f"picture's sine of tilt over the gas's (n {k.sum()}): lean {a[0]:+.3f} +- {a[1]:.3f}")
    json.dump(R, open(os.path.join(B.HERE, "lwt1b_curves.json"), "w"), indent=1)
    open(os.path.join(B.HERE, "lwt1b_curves.out"), "w").write("\n".join(S.L) + "\nInformation only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")


if __name__ == "__main__":
    main()
