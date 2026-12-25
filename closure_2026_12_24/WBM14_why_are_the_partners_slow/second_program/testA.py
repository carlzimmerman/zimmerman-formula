"""Before the real pairs: errors of T and I, and planted slowness of kind. Made-up skies only.  python3 -B testA.py -> testA.out"""
from lib import *
g = np.random.default_rng(1); SETS = (("all", WIDE),)
def z(x, k): x = np.where(np.isfinite(x), x, np.nanmedian(x[k])); s = np.sort(x[k]); return ndtri(np.clip(np.searchsorted(s, x) / len(s), .001, .999))
def props(l): p = get(l); k = keep(l); b, at = p["b"], np.arange(len(p["b"])); C, M = p["C"], p["MG"]; return {"bright faint star": z(M[1 - b, at], k), "distance": z(p["d"], k), "error": z(p["err"], k), "clean RUWE": -z(p["R"].max(0), k), "odd colour": -z(abs(SG[l + "|x"]).max(0), k), "blue at its brightness": -z(SG[l + "|x"].mean(0), k), "like in brightness": -z(abs(M[0] - M[1]), k), "near the middle in all (sum of squares)": None}
for f in FOOTS:
    K = {l: Kind(l, f) for l in WIDE}; S = {q: {l: K[l].base(q) for l in WIDE} for q in ("strong", "mid", "close")}; e = {q: {l: S[q][l].std(ddof=1) for l in WIDE} for q in S}
    B = {q: {l: boots(K[l], q, sky(l if q != "close" else CL[l])[0], 60).std(ddof=1) for l in WIDE} for q in S}
    print(f, "pairs weak/strong/middle/close:", {l: (len(K[l].weak), len(K[l].strong), len(K[l].mid), len(K[l].close)) for l in WIDE}); print("  errors, skies:", {q: {l: round(float(e[q][l]), 4) for l in WIDE} for q in S}); print("  errors, resampling:", {q: {l: round(float(B[q][l]), 4) for l in WIDE} for q in S})
    E_ = {q: {l: max(e[q][l], B[q][l]) for l in WIDE} for q in S}; w = join({l: 0 for l in WIDE}, E_["strong"])[1]; J = {q: sum(w[l] * (S[q][l] - S[q][l].mean()) for l in WIDE) for q in S}; j = {q: np.sqrt(sum((w[l] * E_[q][l]) ** 2 for l in WIDE)) for q in S}; wm = j["mid"] ** -2 / (j["mid"] ** -2 + j["close"] ** -2); print("  weights", {l: round(float(w[l]), 2) for l in w}, "joined errors T %.4f middle %.4f close %.4f I %.4f" % (j["strong"], j["mid"], j["close"], (j["mid"] ** -2 + j["close"] ** -2) ** -.5), " scatter over skies of T %.4f, I %.4f" % (J["strong"].std(ddof=1), (wm * J["mid"] + (1 - wm) * J["close"]).std(ddof=1)))
    if f == "canonical":
        print("  the law's own pull on the contrast (law skies minus Newton skies): strong", {l: round(float(K[l].base("strong", "B_" + f).mean() - S["strong"][l].mean()), 4) for l in WIDE}, "middle", {l: round(float(K[l].base("mid", "B_" + f).mean() - S["mid"][l].mean()), 4) for l in WIDE})
    print("  planted kinds: 3 per cent of ln speed for each unit of the property's normal score, all lists; T, middle, close, and I/T")
    P = {l: props(l) for l in WIDE}; Pc = {l: props(CL[l]) for l in WIDE}
    X = {l: space(l) for l in WIDE}; cen = {l: X[l][0][K[l].A["strong"].ravel()].mean(0) for l in WIDE}
    for nm in P["U"]:
        o = {}
        for q in S:
            v = {}
            for l in WIDE:
                h = (P[l] if q != "close" else Pc[l])[nm]
                if h is None: x = X[l][0 if q != "close" else 1]; r = -np.log((x ** 2).sum(1)); k = keep(l if q != "close" else CL[l]); h = r - r[k].mean()
                V = sky(l if q != "close" else CL[l])[:24]; v[l] = (K[l].con(q, V - .03 * h) - K[l].con(q, V)).mean()
            o[q] = sum(w[l] * v[l] for l in WIDE)
        I = wm * o["mid"] + (1 - wm) * o["close"]; print("    %-42s %+.4f %+.4f %+.4f   %s" % (nm, o["strong"], o["mid"], o["close"], "%.2f" % (I / o["strong"]) if abs(o["strong"]) > .002 else "T too small"), flush=True)
print("balance: largest moment left over (in spreads), effective number of pairs, canonical / alt"); [print("  ", l, Kind(l, "canonical").info, Kind(l, "alt").info) for l in WIDE]
