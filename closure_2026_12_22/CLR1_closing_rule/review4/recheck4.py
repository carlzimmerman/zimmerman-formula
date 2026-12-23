"""Recount for addendum 2, final draft: plain errors, table rows and best places, from the lanes' json files. python3 -W ignore -B recheck4.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, re
from scipy.stats import chi2, norm
U = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); C = U + "/CLR1_closing_rule/"
z = lambda x, n: float(norm.isf(chi2.sf(x * x, n) / 2)); J = lambda p: json.load(open(U + "/" + p)); R = lambda p: open(U + "/" + p).read()
print("plain errors"); 
for n, x, k, w in (("one stiffness, best", 8.5, 3, 8.0), ("same, alt", 10.2, 3, 9.7), ("KiDS sum", 5.32, 5, 4.2), ("alt", 5.43, 5, 4.3), ("paid for", 5.32, 3, 4.7), ("alt", 5.43, 3, 4.8),
    ("both skies", 5.724, 5, 4.6), ("alt", 5.588, 5, 4.5), ("paid for", 5.724, 3, 5.08), ("alt", 5.588, 3, 4.95), ("both cluster kinds", 6.51, 6, 5.2), ("alt", 6.26, 6, 5.0), ("start speed", 6.35, 6, 5.1), ("alt", 6.17, 6, 4.9), ("starts to 300", 6.28, 5, 5.2), ("alt", 5.94, 5, 4.8), ("pairs in", 6.14, 6, 4.8), ("alt", 6.01, 6, 4.7)):
    print(f"  {n}: {x} on {k} numbers = {z(x, k):.3f}, page {w}  {'ok' if abs(z(x, k) - w) < .06 else 'DIFFERS'}")
T, L1 = J("TNG1_second_gas_simulation/tng1_words.json"), J("KWH2_light_on_a_second_sky/kwh2_line1.json")
print("table of section 1: soft clock one sky, both skies; 2 per Mpc by KTP1's grade (way B; way A; LHL1's way); line 1 one sky | both skies | both skies by LHL1's way")
for a, b in (("beside: the sky as it was", "the sky as it was, t 0"), ("beside: DESI's heavy ones in crowds", "DESI's crowds, t 0.49"), ("stripped ones, directly (t_d)", "TNG300, stripped ones directly"), ("TNG300's t", "TNG300, main reading"), ("Simba's t", "Simba"), ("beside: none of them in the sky", "none of the lost ones in the sky")):
    for f in ("canonical", "alt"):
        t, l = T[f + "|" + a], L1[f + "|" + b]; print(f"  {b}, {f}: {t['W1']:.2f}, {l['both']:.2f}; {t['W2']:.2f}; {t['W2_A']:.2f}; {t['W2_indirect']:.2f}; {t['line']} | {l['line']} | {l['line_indirect']}")
print("where light and clusters (with rotation) are least, by kwh2_sum.out: KiDS alone, both skies")
o = R("KWH2_light_on_a_second_sky/kwh2_sum.out").split("\nalt:")
for f, s in zip(("canonical", "alt"), o):
    r = [list(map(float, m)) for m in re.findall(r"^\s+([\d.]+)\s+([\d.]+): ([\d.]+), ([\d.]+), ([\d.]+) \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \| ([\d.]+)", s, re.M)]
    for n, c in (("KiDS", 2), ("both", 4)):
        q = sorted((round((v[c] ** 2 + v[5] ** 2) ** .5, 2), v[0], v[1]) for v in r); print(f"  {f} {n}: light with clusters", q[:3], "| light alone", sorted((v[c], v[0], v[1]) for v in r)[:4])
    print(f"  {f}: sums come back within", max(abs(z((v[4]**2 + v[5]**2 + v[6]**2 + v[7]**2) ** .5, 5) - v[8]) for v in r), "| weakest row, settings at 5 or more:", sum(v[4] >= 5 for v in r), "of", len(r), "most", max(v[4] for v in r))
