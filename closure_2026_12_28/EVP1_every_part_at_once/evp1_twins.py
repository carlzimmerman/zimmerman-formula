#!/usr/bin/env python3
"""EVP1, a comparison without any theory: gas-rich galaxies of the same ordinary mass, size and gas share, measured in two ways, and how much cold mass each has room for.
    python3 -W ignore -B evp1_twins.py   -> evp1_twins.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, math, numpy as np, evp1_lib as E
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
S, k = E.S_, E.K5; u = E.U["A"]; UM, UR, US = np.log10(u["Mb"]), np.log10(u["R"]), u["Ms"] / u["Mb"]; i0 = np.r_[S["i0"], len(S["R"])]; inc = np.degrees(E._I); rows = []
P("EVP1 twins: SPARC galaxies with a rotation curve against the 99 gas-rich ultra-diffuse galaxies of HBM5, no theory used in the pairing")
P(f"  the 99: middle log mass {np.median(UM):.2f}, radius {10 ** np.median(UR):.1f} kpc, star share {np.median(US):.2f}")
for n, q in enumerate(E._q):
    if inc[n] < 30: continue
    sl = np.arange(i0[n], i0[n + 1]); M, s = S["Mb"][sl[-1], k], E.SSH[sl[-1], k]
    if s >= .35: continue
    j = [(abs(math.log10(S["R"][a]) - np.median(UR)), a) for a in sl]; d, a = min(j)
    if abs(math.log10(M) - np.median(UM)) > .4 or d > .12: continue
    gb, go = E.GBK[a, k], 10 ** S["GO"][a] * E.CV; rows.append((q["name"], math.log10(M), S["R"][a], s, (go - gb) * S["R"][a] ** 2 / E.GK / M, *[math.log10(go / E.LAW(gb, E.AK[f])) for f in E.FEET]))
P(f"  SPARC galaxies within 0.4 dex in mass, 0.12 dex in radius, star share under 0.35, tilt 30 or more: {len(rows)}"); P("    name          log M   R kpc  stars   cold over ordinary mass inside R   off the law, canonical / alt")
for r in sorted(rows, key=lambda r: -r[4]): P("    %-12s %5.2f  %5.1f   %.2f   %6.1f                            %+.2f / %+.2f" % r)
c = np.array([r[4] for r in rows]); m = [np.array([r[5 + i] for r in rows]) for i in (0, 1)]; se = lambda x: 1.2533 * np.std(x, ddof=1) / math.sqrt(len(x))
def want(f, D): X = np.geomspace(.2, 12, 60); d = [E.part3(dict(E.base, X0=x), f) for x in X]; return float(np.interp(D, d, X))
for i, f in enumerate(E.FEET):
    D, e = E.D3[f]; a, b = float(np.median(m[i])), float(se(m[i])); z = (a - D) / math.hypot(b, e); P(f"  [{f}] pull off the law: twins with curves {a:+.3f} +- {b:.3f} (middle), ultra-diffuse class {D:+.3f} +- {e:.3f}: {z:.1f} errors apart. Cold over ordinary mass: twins {np.median(c):.1f} (middle half {np.percentile(c, 25):.1f} to {np.percentile(c, 75):.1f}); class {want(f, D):.1f} (two errors {want(f, D - 2 * e):.1f} to {want(f, D + 2 * e):.1f}); AGC 114905 0.4 (up to 1.6)")
q = [i for i, r in enumerate(rows) if r[3] < .2]; TH = dict(canonical=-.215, alt=-.252)
for i, f in enumerate(E.FEET):
    D, e = E.D3[f]; g = lambda x, d: (float(np.median(x)) - d) / math.hypot(se(x), e); P(f"  [{f}] rows: only twins with a star share under 0.2 ({len(q)}): middle {np.median(m[i][q]):+.3f} +- {se(m[i][q]):.3f}, {g(m[i][q], D):.1f} errors apart; the class read with thicker discs ({TH[f]:+.3f}): {g(m[i], TH[f]):.1f} errors apart, {g(m[i][q], TH[f]):.1f} with those few")
P("Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(E.HERE, "evp1_twins.out"), "w").write("\n".join(OUT) + "\n")
