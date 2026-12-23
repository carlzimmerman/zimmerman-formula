"""KMP3W step 3: THE READING, once per footing. python3 -B -W ignore kmp3_read.py canonical|alt -> kmp3_read_<footing>.out, .json"""
import sys, json; FTG = sys.argv[1]; from kmp3_lib import *; import subprocess; OUT.clear(); F = fresh(); R = {}
assert subprocess.run(["git", "-C", HERE, "status", "--porcelain", "--", "FROZEN_CRITERIA.md", "AMENDMENT_A1.md"], capture_output=True, text=True).stdout.strip() == "" and not os.path.exists(HERE + f"/kmp3_read_{FTG}.json"), "rules not committed, or already read"
def P_(how="W20", cut=3., extra=(), sel=lambda d: np.ones(len(d), bool), sets=SETS, mod=None): return [prep((mod(F[s]) if mod else F[s])[sel(mod(F[s]) if mod else F[s])].reset_index(drop=True), s, ft=FTG, how=how, cut=cut, extra=extra) for s in sets]
def put(k, r, names=SETS): R[k] = r; say(f"{k:34s} " + "  ".join(f"{n} {o['q']:+.3f} +- {o['err']:.3f}" for n, o in zip(names, r[:-1])) + (f"   TOGETHER {r[-1]['q']:+.4f} +- {r[-1]['err']:.4f} ({r[-1]['z']:+.1f})  n {r[-1]['n']}")); return r[-1]
M = P_(); q = put("q, all discs, W20", many(M, nb=1000)); lo = [p.use & lone(p) for p in M]; ql = put("q_lone", many(M, lo, nb=1000)); qb = put("q_bare, line shape and size out", many(P_(extra=("shape", "size")), nb=1000))
W0 = P_(cut=1e9); sp = split(W0); R["split"] = sp; say("split, all:  " + show(sp)); sl = split(W0, lo); R["split_lone"] = sl; say("split, lone: " + show(sl)); say("split, each set: " + "  |  ".join(s + ": " + show(split([p])) for s, p in zip(SETS, W0)))
word = "HOLDS" if q["z"] <= -3 else "GONE" if abs(q["z"]) < 2 and q["q"] + .102 >= 3 * q["err"] else "CANNOT TELL"; V = {}
V["1 W50"] = put("1 W50", many(P_("W50")))
for i, s in enumerate(SETS): V[f"{i + 2} without {s}"] = put(f"{i + 2} without {s}", many([p for p, t in zip(M, SETS) if t != s]), [t for t in SETS if t != s])
V["5 snr 15 up"] = put("5 signal to noise 15 up", many(P_(sel=lambda d: (d.snr >= 15).values))); V["6 beyond 60"] = put("6 beyond 60 Mpc", many(P_(sel=lambda d: (d.D > 60).values))); V["7 crowded tenth out"] = put("7 most crowded tenth out", many(M, [p.use & (p.y < np.quantile(p.y[p.use], .9)) for p in M])); V["8 motions"] = dict(q, q=q["q"] + .015, z=(q["q"] + .015) / q["err"]); say(f"8 0.015 added back for motions: {V['8 motions']['q']:+.4f} ({V['8 motions']['z']:+.1f})")
frag = [k for k, v in V.items() if (word == "HOLDS" and v["z"] > -2) or (word == "GONE" and v["z"] <= -3)]; zs, zc = sp["q"] / sp["eq"], sp["c"] / sp["ec"]
kind = "BOTH" if zs <= -3 and zc >= 3 else "ALL ALIKE" if zs <= -3 else "SLOW TAIL" if zc >= 3 and abs(zs) < 2 else "CANNOT TELL"
say(f"WORD [{FTG}]: {word}{', FRAGILE ' + str(frag) if frag else ''} | kind: {kind} | {'HOLDS AMONG THE LONE' if ql['z'] <= -3 else 'lone: not shown'} | {'OUTLIVES LINE SHAPE AND SIZE' if qb['z'] <= -3 else 'bare: not shown'}"); R["word"] = [word, frag, kind, ql["z"] <= -3, qb["z"] <= -3]
# information
def wise(d): d = d.copy(); m = -.4 * (22.5 - 2.5 * np.log10(np.maximum(d.w1, 1e-3)) - 5 * np.log10(d.D * 1e5)); k = d.w1 > 0; m = m - np.median((m - d.lms)[k]); d["lms"] = np.where(k, m, d.lms); d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); return d[(d.mb >= 9) & (d.mb <= 11.5)].reset_index(drop=True)
put("info: star masses from WISE", many(P_(mod=wise))); put("info: size only out", many(P_(extra=("size",)))); put("info: shape only out", many(P_(extra=("shape",))))
def arecibo(d): d = d[(d.WA50 > 0) & (d.WA20 > 0)].copy(); d["W50"], d["W20"] = d.WA50, d.WA20; return d.reset_index(drop=True)
put("info: set one, ALFALFA's W20", many([prep(arecibo(F["one"]), "one", ft=FTG)]), []); put("info: set one, same discs, FASHI W20", many([prep(F["one"][(F["one"].WA50 > 0) & (F["one"].WA20 > 0)].reset_index(drop=True), "one", ft=FTG)]), [])
for sh in (-25., 25.):
    ys, us = [], []
    for p in M: D2 = p.D + sh; ok = p.use & (D2 > 10) & (D2 < 132); N = BIG.count(B.unit(p.d.ra, p.d.dec), D2, None); n, _ = L.overmean(N, D2, ok); ys.append(np.log10(1 + n)); us.append(ok)
    put(f"info: placebo, {sh:+.0f} Mpc", many(M, us, ys))
for p, s in zip(M, SETS): d = p.d[p.use]; k = (d.w1 > 0).values; m = -.4 * (22.5 - 2.5 * np.log10(np.maximum(d.w1, 1e-3)) - 5 * np.log10(d.D * 1e5)) - d.lms; X = p.X[p.use][k]; v = m.values[k]; y = p.y[p.use][k]; b = np.linalg.lstsq(np.c_[y, X], v, rcond=None)[0][0]; say(f"info: WISE less colour star mass per unit of y, {s}: {b:+.3f} dex")
b, r, s_ = 0, 0, 0; k = [np.linalg.lstsq(np.c_[p.y[p.use], p.X[p.use]] / p.s[p.use][:, None], (p.u_[p.use]), rcond=None)[0][0] for p in M]; say("info: slope of log speed on y by set " + str(np.round(k, 4).tolist()))
json.dump(R, open(HERE + f"/kmp3_read_{FTG}.json", "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)); open(HERE + f"/kmp3_read_{FTG}.out", "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
