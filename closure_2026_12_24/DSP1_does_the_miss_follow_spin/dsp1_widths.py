"""DSP1, beside the word, no vote: the same two slopes (gas share, spin) in discs with one hydrogen line width each, every line built from the law as in LWT1 (its first program put right).
python3 -W ignore -B dsp1_widths.py E|O canonical|alt [out folder]     E: edge-on, O: GSH1's own discs at 45 to 80 degrees
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, inspect, json; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); W1 = os.path.join(HERE, "..", "LWT1_line_width_reading"); sys.path[:0] = [W1, os.path.join(W1, "second_program")]
import numpy as np, lwt1_lib as L
src = inspect.getsource(L.level); assert src.count("* s0 / F[q][1]") == 1; exec(compile(src.replace("* s0 / F[q][1]", ""), "level", "exec"), L.__dict__)
import lwt1 as Z
L10 = np.log10; g, m = sys.argv[1:3]; OUTD = sys.argv[3] if len(sys.argv) > 3 else HERE; out = []; a0 = L.A0[m]
def say(s): print(s, flush=True); out.append(s)
(t, slp), = Z.tables(); d = L.donors("SPARC"); e = Z.group(t, g); pk = L.pick(d, e["mb"], e["x"], K=3); y = L10(e["W"]) - L.logw(e, a0, slp, d, pk)
XS = np.linspace(.1, 8, 40); WS = XS * np.exp(-XS); WS /= WS.sum(); rh = L.RH(e["mg"] - L.HE); bu = np.clip((e["sersic"] - 1) / 5, 0, .5); n = len(y)
def parts(w):
    v2 = L.curve(e["ms"], e["mg"], e["Rd"], rh, w, a0, bu); V = np.sqrt(v2); jg = (w * L.U * V).sum(1) / w.sum(1) * rh; X = np.minimum(e["Rd"][:, None] * XS / rh[:, None], L.U[-1]); q = np.clip((X - L.U[0]) / L.DU, 0, len(L.U) - 1.001); k = q.astype(int); f = q - k; i = np.arange(n)[:, None]; Vs = V[i, k] * (1 - f) + V[i, k + 1] * f; Vs = np.where(X < L.U[0], V[:, :1] * np.sqrt(X / L.U[0]), Vs); js = (WS * XS * Vs).sum(1) * e["Rd"] * (1 - bu); return v2, js, jg
o = [parts(d["w"][pk[:, k]]) for k in range(3)]; js, jg = (np.mean([q[c] for q in o], 0) for c in (1, 2)); Ms, Mg = 10 ** e["ms"], 10 ** e["mg"]; s = L10((Ms * js + Mg * jg) / (Ms + Mg)); mb = e["mb"]
two = lambda y, w=None: L.beta(y, e["x"], mb, w, extra=[s])      # gas share, mass, spin
one = lambda y, w=None: L.beta(y, e["x"], mb, w)
al = L.beta(s, e["x"], mb); X = np.c_[np.ones(n), mb - 10.3, (mb - 10.3) ** 2]; rel = s - X @ np.linalg.lstsq(X, s, rcond=None)[0]; rel -= np.median(rel); left = s - al * e["x"]; left -= np.c_[X] @ np.linalg.lstsq(X, left, rcond=None)[0]
def turned(run=1, B0=.055):
    """width change if the charge turned by spin as in the front-runner, last ring at 1.1 hydrogen radii"""
    r = L.U[None] * rh[:, None]; sin = np.sin(np.radians(e["inc"])); v = 0.
    for k in range(3):
        w = d["w"][pk[:, k]]; v2 = o[k][0]; gN = v2 / r; gN = gN ** 2 / (a0 + gN); q = 1 - np.clip(B0 * 10 ** (2 * rel[:, None]) * np.minimum(L.U / 1.1, 1)[None] ** (2 * run), 0, .9); bb = a0 - a0 * q - gN * q; G_ = (-bb + np.sqrt(bb * bb + 4 * q * a0 * gN)) / (2 * q); f = lambda z: L10(L.width(L.line(L.turn(z, w, 9.), w, sin))); v = v + (f(G_ * r) - f(v2)) / 3
    return v
rng = np.random.default_rng(1); bt = np.array([[one(y, w), *two(y, w)[[0, 2]]] for w in (np.bincount(rng.integers(0, n, n), minlength=n).astype(float) for _ in range(60))]).std(0); a = two(y); R = dict(n=n, seen=[one(y), a[0], a[2]], e=bt.tolist(), spin_on_gas=float(al), spin_left=float(1.4826 * np.median(abs(left))))
say(f"[{m}] {dict(E='edge-on, 80 to 90', O='GSH1 discs, 45 to 80')[g]}, {n} discs; spin on gas share {al:+.2f}, spin left beside mass and gas share {R['spin_left']:.3f} dex"); say(f"   seen:            gas share alone {one(y):+.3f} +- {bt[0]:.3f}, gas share beside spin {a[0]:+.3f} +- {bt[1]:.3f}, spin {a[2]:+.3f} +- {bt[2]:.3f} (chance only)")
z0 = z = turned(); b = two(z); R["turned"] = [one(z), b[0], b[2]]; say(f"   turning charge asks for:  {one(z):+.3f}, {b[0]:+.3f}, {b[2]:+.3f} (no errors in the spins)")
base = L.logw(e, a0, slp, d, pk)
for h in ("moster", "behroozi"): z = L.logw(e, (h, 0., 0.), slp, d, pk) - base; b = two(z); R[h] = [one(z), b[0], b[2]]; say(f"   ordinary halos, {h}:  {one(z):+.3f}, {b[0]:+.3f}, {b[2]:+.3f}")
z = L.logw(dict(e, Rd=e["Rd"] * 10 ** .08), a0, slp, d, pk) - base; say(f"   stars' sizes all 0.08 dex larger move the forecast width by {np.median(z):+.4f}"); st = L10(e["Rd"]); b = L.beta(y, e["x"], mb, extra=[st]); R["length"] = [float(b[0]), float(b[2])]; say(f"   disc length in place of spin: gas share {b[0]:+.3f}, disc length {b[2]:+.3f}")
bw = lambda y, k: (lambda p: (p[0], p[1]))(biw(y[k], k))
def biw(yy, k):
    """biweight in place of Huber: far discs count nothing"""
    j = np.floor((mb[k] - 9) / .25).astype(int); j -= j.min(); C = np.c_[e["x"][k], s[k], mb[k], np.eye(j.max() + 1)[j]]; w = np.ones(len(yy))
    for _ in range(40): p = np.linalg.lstsq(C * w[:, None] ** .5, yy * w ** .5, rcond=None)[0]; r = yy - C @ p; u = r / (4.685 * 1.4826 * np.median(abs(r))); w = np.where(abs(u) < 1, (1 - u * u) ** 2, 0)
    return p
al_ = np.ones(n, bool); b = bw(y, al_); R["biweight"] = [float(v) for v in b]; say(f"   far discs count nothing:  gas share {b[0]:+.3f}, spin {b[1]:+.3f}")
D_ = e["D"]; q3 = np.percentile(D_, (33.3, 66.7)); R["by_distance"] = []
for lab, k in ((f"nearer than {q3[0]:.0f} Mpc", D_ < q3[0]), ("between", (D_ >= q3[0]) & (D_ < q3[1])), (f"beyond {q3[1]:.0f} Mpc", D_ >= q3[1])):
    f_ = lambda w=None: L.beta(y[k], e["x"][k], mb[k], w, step=.5, extra=[s[k]]); c = f_(); er = np.std([f_(np.bincount(rng.integers(0, k.sum(), k.sum()), minlength=k.sum()).astype(float))[[0, 2]] for _ in range(60)], 0); tz = L.beta(z0[k], e["x"][k], mb[k], step=.5, extra=[s[k]]); R["by_distance"].append([lab, int(k.sum()), float(c[0]), float(c[2]), *map(float, er), float(tz[2])]); say(f"   {lab:22s} n {k.sum()}: gas share {c[0]:+.3f} +- {er[0]:.3f}, spin {c[2]:+.3f} +- {er[1]:.3f}; a turning charge asks for {tz[2]:+.3f}")
say("DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); json.dump(R, open(os.path.join(OUTD, f"dsp1_widths_{g}_{m}.json"), "w"), indent=1, default=float); open(os.path.join(OUTD, f"dsp1_widths_{g}_{m}.out"), "w").write("\n".join(out) + "\n")
