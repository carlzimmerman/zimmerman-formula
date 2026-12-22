"""BRC2, information after grade.out: how much one galaxy carries, what tilts halos alone, what T2's push does.   python3 -B extra.py -> extra.out
Nothing here changes a word. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, contextlib
from sparc import *
_o = open
with contextlib.redirect_stdout(io.StringIO()):
    src = open(os.path.join(HERE, "grade.py")).read(); ns = {"__file__": os.path.join(HERE, "grade.py"), "__name__": "g"}; exec(src[:src.index('P("BRC2 on SPARC. Lines')], ns)
GG, get, gr, T_of, nu_ = (ns[k] for k in ("GG", "get", "gr", "T_of", "nu_")); n = len(GG); L = _o(os.path.join(HERE, "extra.out"), "w")
def P(t=""): print(t, flush=True); print(t, file=L, flush=True)
W = np.array([q["W"][q["OK"][:, 20]].sum() for q in GG]); o = np.argsort(-W); P("Share of the grader's weight: " + ", ".join(f"{GG[i]['name']} {100 * W[i] / W.sum():.1f}%" for i in o[:8]) + f"; half of it lies in {int(np.searchsorted(np.cumsum(W[o]) / W.sum(), .5)) + 1} of {n} galaxies")
def score(T, f, idx=range(n)): r = gr(T, f, list(idx)); return r["S_ex"]["rms"], r["S_ex"]["U_median"], r["t_ex"], r["sd_ex"], r["medU_lo_ex"], r["medU_hi_ex"], r["S_law"]["rms"]
for f in FOOT:
    P(f"\n=== {f}"); T = {k: T_of(f, k)[0] for k in ("MAIN: halo + T1 + T2", "halo + T1", "T1 alone, no halo", "halos alone, no law", "answering halos alone", "hand rule max(law, Newton of all)")}
    for k, t in T.items():
        lo = np.array([score(t, f, [j for j in range(n) if j != i])[0] for i in o[:12]]) if k.startswith(("MAIN", "halos")) else None; s = score(t, f); eq = []
        for q, x in zip(GG, t): lg = np.log10(np.maximum(SP.nu(q["GB"], FOOT[f]) * q["GB"], 1e-300)) + np.array([np.interp(SP.lU, SP.lN, x[:, j]) for j in range(x.shape[1])]); a, w, _ = Q8.fit_one(q, lg); eq.append(math.sqrt(a / w) if w > 0 else np.nan)
        P(f"  {k:<34} median star mass: slow discs {s[4]:.2f}, fast {s[5]:.2f}; each galaxy's own scatter, median {np.nanmedian(eq):.4f}, mean {np.nanmean(eq):.4f} dex" + (f"; leaving out one of the 12 heaviest: rms {lo.min():.4f} to {lo.max():.4f} (largest without {GG[o[int(np.argmax(lo))]]['name']}), without all 12: {score(t, f, [j for j in range(n) if j not in set(o[:12])])[0]:.4f}" if lo is not None else ""))
    P("  halos alone with every halo's pull times k (information, no law): " + "; ".join(f"{'answering' if a else 'as counted'} k {k:g}: rms {s[0]:.4f}, U {s[1]:.2f}, tilt {s[2]:+.2f}" for a in (0, 1) for k in (.5, .7, 1., 1.4, 2.) for s in [score([np.where(get(f, i, "N") > 0, np.log10(np.maximum(get(f, i, "N") + k * get(f, i, "c_ansN" if a else "c"), 1e-9) / nu_(get(f, i, "N"), A0K[f])), 0.) for i in range(n)], f)]))
    P("  MAIN with every halo's pull times k (T1 and T2 left as they are): " + "; ".join(f"k {k:g}: rms {s[0]:.4f}, U {s[1]:.2f}, tilt {s[2]:+.2f}" for k in (.7, 1., 1.4) for s in [score([np.where(get(f, i, "N") > 0, np.log10(np.maximum(get(f, i, "N") + k * get(f, i, "c") + get(f, i, "T1h") + get(f, i, "T2h"), 1e-9) / nu_(get(f, i, "N"), A0K[f])), 0.) for i in range(n)], f)]))
