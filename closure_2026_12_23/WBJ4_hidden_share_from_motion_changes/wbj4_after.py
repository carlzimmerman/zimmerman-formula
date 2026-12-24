#!/usr/bin/env python3
"""WBJ4 with WBJ3, afterwards (no vote): if only those hidden stars are left whose motion change Gaia cannot see, how many pairs must hide one to give the speeds seen (WBJ3's fit)?
  python3 -B wbj4_after.py CATS DIR U|R        DIR = WBJ3's draws"""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbj4 as Q
sys.path.insert(0, os.path.join(Q.HERE, "..", "WBJ3_hidden_share_from_speeds"))
import wbj_mix as X  # noqa: E402
cats, d, s = sys.argv[1:4]; NK = 12; p = Q.pairs(s, np.load(cats)); _, x, k = Q.read(p); C = p["C"] * k[:, None, None]; real = np.load(os.path.join(d, "real_%s.npz" % s)); F = np.load(os.path.join(d, "draws_%s.npz" % s)); n = len(p["ok"]); m = np.tile(p["ok"], NK); quiet = x <= Q.LINE[3]
D = {q: (F[q][:NK * n][m] if F[q].ndim else NK) for q in F.files}; rng = np.random.default_rng(41); N = len(p["d"]); kick = {"all, straight lines": np.zeros((NK * N, 2)), "unseen only": np.zeros((NK * N, 2)), "unseen, period above 30 yr": np.zeros((NK * N, 2))}; per = np.zeros(NK * N)
sub = lambda i: {q: (v[i] if isinstance(v, np.ndarray) and len(v) == N else v) for q, v in p.items() if q not in ("own", "G12")}
for j in range(NK):
    for name, a in kick.items():
        todo = np.arange(N)
        for r in range(1 if name[0] == "a" else 12):
            dv, v4, P = Q.hidden(sub(todo), rng); bad = np.zeros(len(todo), bool) if name[0] == "a" else Q.chi(dv + Q.noise(C[todo], rng), C[todo]) > Q.LINE[3]
            if "30" in name:
                bad |= P < 30
            a[j * N + todo] = v4; per[j * N + todo] = P if name[:6] == "unseen" else per[j * N + todo]; todo = todo[bad]
            if not len(todo):
                break
out = {}; v, g, sk = (real[q][p["ok"]] for q in ("vt", "gN", "sk"))
for name, a in [("TRIP1 as in WBJ3", None)] + list(kick.items()):
    E = dict(D) if a is None else dict(D, kick=(a * D["ku"][:, None]).astype(np.float32)); t = os.path.join(d, "_u%s.npz" % s); np.savez(t, **E); mx = X.Mix(t, "law")
    for lab, w in (("all pairs", np.ones(N, bool)), ("unchanged pairs", quiet)):
        h = mx.data(v[w], g[w], sk[w]); b = X.fit(mx, h); o = dict(f=b["shares"][0], ef=X.share_error(mx, h, b), A=b["x"], eA=X.error(mx, h, b, .3), al=b["al"], scale=b["scale"], nll=b["nll"], deviance=X.deviance(h, mx.prob(b["x"], b["al"], b["scale"], b["shares"], b["c"]))); out[name + " | " + lab] = o; print(s, "%-28s %-16s" % (name, lab), {q: round(z, 3) for q, z in o.items()}, flush=True)
os.remove(t); json.dump(out, open(os.path.join(Q.HERE, "wbj4_after_%s.json" % s), "w"), indent=1)
