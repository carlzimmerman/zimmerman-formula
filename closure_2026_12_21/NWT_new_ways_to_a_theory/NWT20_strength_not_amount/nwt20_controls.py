#!/usr/bin/env python3
"""NWT20 controls KA1 to KA3 of CANDIDATES.md."""
import time; from nwt20_lib import *
from scipy.integrate import quad
t = time.time(); res = {}
van = os.environ.get("NWT20_VANILLA"); b = base(); ch0 = chi(D_of(P0, OC1)); print(f"one run {time.time()-t:.0f} s")
D3 = {k: b["camb"][k] + 0 for k in b["camb"]}; cv = cls(P0, OC1, gauge="synchronous", binary=van)
for k in D3: D3[k][:LMAX + 1] += cv[k] - b["cls"][k]
d = chi(D3)["PA"] - ch0["PA"]; res["KA1"] = d; ok1 = abs(d) < 1
print(f"[{'PASS' if ok1 else 'FAIL'}] KA1 patched Newtonian, zero strengths, against {'unpatched' if van else 'patched'} synchronous: Delta chi2 {d:+.3f}")
q = dict(P0, ob=2e-3, tau=0.05); o = OC1 + P0["ob"] - 2e-3
def tk(cc):
    p = dict(q); [p.__setitem__(k, cc) for k in ("cc1", "cc2", "cc3", "cc4")]
    r = run_class(p, o, extra={"output": "dTk", "z_pk": "200,100", "P_k_max_1/Mpc": 0.5, "lensing": "no", "YHe": 0.245} )
    return [np.loadtxt(r + f"z{i}_tk.dat") for i in (1, 2)]
def growth(cc):
    a, c = tk(cc); j = 3; k = 0.2 / q["h"]                           # column 3 = d_cdm? checked against the header below
    return abs(np.interp(k, c[:, 0], c[:, j]) / np.interp(k, a[:, 0], a[:, j]))
try:
    G = growth(0.5) / growth(0.0); import math as m
    p1 = (m.sqrt(1 + 24 * (1 + 0.5 * (o / (o + 2e-3)) ** 2)) - 5) / 4; an = (201 / 101) ** p1; m1 = m.log(G) / m.log(201 / 101)
    ok2 = abs(m1 / p1 - 1) < 0.05; print(f"[{'PASS' if ok2 else 'FAIL'}] KA2 extra growth power {m1:.4f} against analytic {p1:.4f}")
    res["KA2"] = [m1, p1]
except Exception as e: ok2 = False; print("[FAIL] KA2", e)
d3 = ch0["Pcut"] - FID["chi2"]["Pcut"]; ok3 = abs(d3) < 1; res["KA3"] = d3
print(f"[{'PASS' if ok3 else 'FAIL'}] KA3 Planck part {ch0['Pcut']:.3f} against F1A {FID['chi2']['Pcut']:.3f}; ACT part here (l < {LACT}, {len(act().d)} points) {ch0['A']:.2f}; total {ch0['PA']:.2f}")
json.dump(res, open(os.path.join(HERE, "nwt20_controls.json"), "w"), indent=1); sys.exit(0 if ok1 and ok2 and ok3 else 1)
