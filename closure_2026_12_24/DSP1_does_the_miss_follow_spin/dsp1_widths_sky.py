"""DSP1, beside the word, no vote: what gas-share and spin slopes line widths would show if the law, or a turning charge, were true and only the listed errors (star mass 0.12 dex, gas mass as listed, distance, star size 0.08) were in them.
python3 -W ignore -B dsp1_widths_sky.py E|O canonical|alt N [out folder]     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; a = sys.argv[1:]; N = int(a[2]); OUTD = a[3] if len(a) > 3 else os.path.dirname(os.path.abspath(__file__)); sys.argv = [sys.argv[0], a[0], a[1], os.environ.get("TMPDIR", "/tmp")]
import io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): import dsp1_widths as W
L, e, d, pk, a0, n, L10 = W.L, W.e, W.d, W.pk[:, :1], W.a0, W.n, W.L10; lines = []
def say(s): print(s, flush=True); lines.append(s)
sin = np.sin(np.radians(e["inc"])); F = lambda q: L.logw(q, a0, W.slp, d, pk, e=1e-5, shrink=False, sin=sin)
true = F(e); T = W.turned(); rng = np.random.default_rng(2)
def slopes(q, y):
    w = d["w"][pk[:, 0]]; v2 = L.curve(q["ms"], q["mg"], q["Rd"], L.RH(q["mg"] - L.HE), w, a0, W.bu); V = np.sqrt(v2); rh = L.RH(q["mg"] - L.HE); jg = (w * L.U * V).sum(1) / w.sum(1) * rh; X = np.minimum(q["Rd"][:, None] * W.XS / rh[:, None], L.U[-1]); z = np.clip((X - L.U[0]) / L.DU, 0, len(L.U) - 1.001); k = z.astype(int); f = z - k; i = np.arange(n)[:, None]; Vs = V[i, k] * (1 - f) + V[i, k + 1] * f; Vs = np.where(X < L.U[0], V[:, :1] * np.sqrt(X / L.U[0]), Vs); js = (W.WS * W.XS * Vs).sum(1) * q["Rd"] * (1 - W.bu); A, B = 10 ** q["ms"], 10 ** q["mg"]; s = L10((A * js + B * jg) / (A + B)); c = L.beta(y, q["x"], q["mb"], extra=[s]); return L.beta(y, q["x"], q["mb"]), c[0], c[2]
say(f"[{a[1]}] {a[0]}, {n} discs, {N} made-up skies each: gas share alone / gas share beside spin / spin (spread)")
for lab, sD, sM in (("distance error 0.07 dex", .07, .12), ("distance error 0.04 dex", .04, .12), ("distance error 0.10 dex", .10, .12), ("distance 0.07, star mass 0.20", .07, .20)):
    o = {"law": [], "turning charge": []}
    for _ in range(N):
        dD = sD * rng.normal(size=n); q = dict(e, ms=e["ms"] + 2 * dD + sM * rng.normal(size=n), mg=e["mg"] + 2 * dD + e["eg"] * rng.normal(size=n), Rd=e["Rd"] * 10 ** (dD + .08 * rng.normal(size=n))); q["mb"], q["x"] = L.xof(q["ms"], q["mg"]); f = F(q); [o[t].append(slopes(q, true + z - f)) for t, z in (("law", 0.), ("turning charge", T))]
    say(f"   {lab:32s} " + ";  ".join(f"{t} " + " / ".join(f"{v:+.3f}" for v in np.mean(c, 0)) + f" ({np.std(c, 0)[2]:.3f})" for t, c in o.items()))
say("DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(OUTD, f"dsp1_widths_sky_{a[0]}_{a[1]}.out"), "w").write("\n".join(lines) + "\n")
