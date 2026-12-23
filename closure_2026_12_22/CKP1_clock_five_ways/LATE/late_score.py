"""LATE step 2: the score of the lone pairs against the time of softening. Data D and weight as WGH1 and KTP1. python3 -B late_score.py [mutate] -> late_score[_MUTATE].out, late_score.json
mutate: the push acts 3.8 Gyr whatever z_s; then the late times must no longer be free, exit 1."""
from late_common import *; import json; MUT = "mutate" in sys.argv; RW = ("main", "held 3", "back first"); L = []; J = {}; a0_, s0_ = .5 * math.log(AL), .5 * ER / AL
ln = lambda *x: L.append(" ".join(str(y) for y in x)); G5 = np.array([0, .3, .6, 1.2, 2.1, 2.9, 3.8])
def rep(p13, i=None):
    """p13[row][draw][ring] -> score as WGH1: the milder of the published draw and the mean of the others, weakest row. Rows: five data rows with the first forecast row, then the other forecast rows with the main data"""
    R = list(p13); g = np.array([[score(*DD[d, k], np.log(p13[R[0]][k]), a0_, s0_) for d in range(5)] + [score(*DD[0, k], np.log(p13[r][k]), a0_, s0_) for r in R[1:]] for k in range(13)]); w = g.min(1); n = list(DN) + R[1:]; k = g[0].argmin(); return min(w[0], w[1:].mean()), n[k], min(g[0, 0], g[1:, 0].mean())
def at(Pt, tg, zs, rd):
    """P[t][ring] at the softening zs"""
    return mean_P(tg, Pt, .5 if MUT else zs, "M" if MUT else rd)
z, r = desi_z(); ln("real pairs per ring", np.bincount(r, minlength=4).tolist(), "median redshift", round(float(np.median(z)), 3), "16 and 84 per cent", np.round(np.percentile(z, [16, 84]), 3).tolist())
for zs in ZS: t = np.concatenate(tons(zs, "S")); ln(f"z_s {zs}: median pair {tons(zs, 'M')[0][0]:.2f} Gyr under slow fall; each pair on its own: mean {t.mean():.2f}, share of pairs seen after the softening {np.mean(t > 0):.2f}")
one = {"main": np.ones((13, 4))}; ln(f"no slow fall at all: main {rep(one)[2]:.2f}, weakest row {rep(one)[0]:.2f}")
ln(""); ln("== two-body replay (MGP1): score, weakest row; M = all pairs as the median one, S = each pair its own time")
for f in FT:
    Q = {x: np.load(f"{HERE}/replay_{f}_{x.replace(' ', '_')}.npy") for x in RW}
    for i, m in enumerate(MUS(f)):
        out = []
        for zs in ZS:
            for rd in "MS": s = rep({x: np.array([at(Q[x][i, :, k] / Q[x][i, 0, k], G5, zs, rd) for k in range(13)]) for x in RW}); J[f"replay|{f}|{m}|{zs}|{rd}"] = s[0]; out.append(f"{zs}{rd} {s[0]:.2f}")
        ln(f"{f:9s} mu_K {m:4}: " + "  ".join(out))
B = HERE + "/box/"; KO = XK + "/out/"; ld = lambda p: np.load(p)["s"].mean(0); ex = lambda p: os.path.exists(B + p + ".npz")
def kt(r, f, m): v = [np.load(x)["s"].mean(0) for x in [f"{KO}{r}_{f}_{m}.npz"] + [f"{KO}{r}_{f}_{m}@{k}.npz" for k in (1, 2)] if os.path.exists(x)]; return np.mean(v, 0)
if ex("main_none"):
    ln(""); ln("== KTP1's box, push only for the last t Gyr: P per ring"); T3 = (.6, 1.2, 2.1)
    for f in FT:
        for m in (0, WIN[f], 2):
            C = {}
            for row in ("main", "R5"):
                tw = lambda t: ld(B + ("main_none" if row == "main" else f"R5_canonical_none_{t}") + ".npz"); have = [t for t in T3 if ex(f"{row}_{f}_{m:g}_{t}")]
                if not have: continue
                P = [np.ones(4)] + [ld(f"{B}{row}_{f}_{m:g}_{t}.npz") / tw(t) for t in have] + [kt(row, f, m) / kt(row, "canonical", "none")]; C[row] = (np.array([0] + have + [3.8]), np.array(P)); ln(f"{f} mu_K {m} {row}: " + "; ".join(f"{t} Gyr " + " ".join(f"{x:.2f}" for x in p) for t, p in zip(*C[row])))
            if "main" not in C: continue
            out = []
            for zs in ZS:
                for rd in "MS": s = rep({x: np.tile(at(C[x][1], C[x][0], zs, rd), (13, 1)) for x in C}); J[f"box|{f}|{m}|{zs}|{rd}"] = s[0]; out.append(f"{zs}{rd} {s[0]:.2f} ({s[1]})")
            ln(f"   score {f} mu_K {m} rows {'+'.join(C)}: " + "  ".join(out))
            fine = np.arange(.02, .5, .005)
            for rd in "MS": v = np.array([rep({x: np.tile(at(C[x][1], C[x][0], q, rd), (13, 1)) for x in C})[0] for q in fine]); c = lambda l: (f"{fine[np.flatnonzero(v > l)[0]]:.2f}" if (v > l).any() else "never"); J[f"cross|{f}|{m}|{rd}"] = [c(3), c(5)]; ln(f"   reading {rd}: first above 3 at z_s {c(3)}, first above 5 at z_s {c(5)}")
print("\n".join(L)); free = [k for k, v in J.items() if "|0.05|" in k and "cross" not in k and v <= 3]; bad = MUT and not free
open(f"{HERE}/late_score{'_MUTATE' if MUT else ''}.out", "w").write("\n".join(L) + (f"\ncontrol: free cells at z_s 0.05: {len(free)}; exit {1 if bad else 0}" if MUT else "") + "\n")
if not MUT: json.dump(J, open(HERE + "/late_score.json", "w"), indent=0)
sys.exit(1 if bad else 0)
