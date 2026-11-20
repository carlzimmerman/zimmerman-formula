#!/usr/bin/env python3
"""CAG5 extraction (no model): Schrabback et al. 2021 Tables 1, 2, 7, 8, 9 and Chiu et al. 2018 Table 2 from ar5iv text renders.
    python3 -I cag5_extract.py <dir with 2009.07591.txt and 1711.00917.txt>   -> cag5_spt.json, extract.out
Each table is cut between its caption line and the next caption; rows start at a 'SPT-CL J' name line."""
import sys, os, re, json, math
D = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__))
S = open(os.path.join(D, "2009.07591.txt")).read().split("\n"); C = open(os.path.join(D, "1711.00917.txt")).read().split("\n")
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
def block(L, start, stop):
    i = next(k for k, l in enumerate(L) if l.strip().startswith(start)); j = next(k for k in range(i + 1, len(L)) if L[k].strip().startswith(stop)); return L[i:j]
def name(l):
    m = re.search(r"SPT-CL\s+\$?J\$?\s*(\d{4})\s*\$-\$\s*(\d{4})", l); return f"J{m.group(1)}-{m.group(2)}" if m else None
def rows(B):
    out = []; cur = None
    for l in B:
        n = name(l)
        if n: cur = [n]; out.append(cur); continue
        if cur is not None and l.strip(): cur.append(l.strip())
    return out
NUM = r"(-?\d+(?:\.\d+)?)"
def val(t):
    """'$6.0_{-2.2}^{+2.4}\\pm 1.1\\pm 0.3$' -> (6.0, sigma) with sigma = quadrature(mean asym, +- terms)."""
    t = t.replace("$", "").replace(" ", "")
    m = re.match(NUM + r"(?:_\{-" + NUM + r"\}\^\{\+" + NUM + r"\}|\^\{\+" + NUM + r"\}_\{-" + NUM + r"\})?((?:\\pm" + NUM + r")*)", t)
    if not m: return None
    v = float(m.group(1)); asym = []
    if m.group(2): asym = [float(m.group(2)), float(m.group(3))]
    elif m.group(4): asym = [float(m.group(5)), float(m.group(4))]
    pms = [float(x) for x in re.findall(r"\\pm" + NUM, m.group(6) or "")]
    s2 = (sum(asym) / 2) ** 2 if asym else 0.0
    if not asym and pms: s2 = pms[0] ** 2; pms = pms[1:]
    s2 += sum(p * p for p in pms)
    return dict(v=v, s=math.sqrt(s2), dn=asym[0] if asym else None, up=asym[1] if asym else None, pm=pms)
OUT = dict(schrabback={}, chiu2018={})
# ---------------- Schrabback Table 1 (mosaics) and Table 2 (single pointing): z, xi, M500,SZ
for tab, stop, kind in (("Table 1:", "Table 2:", "mosaic"), ("Table 2:", "Note.", "single")):
    for r in rows(block(S, tab, stop)):
        z = val(r[1]); xi = float(r[2]); msz = val(r[7] if kind == "mosaic" else r[5])
        OUT["schrabback"].setdefault(r[0], {}).update(z=z["v"], z_err=z["s"], xi=xi, M500SZ=msz["v"], kind=kind)
# ---------------- Tables 7 (mosaic, X-ray centre), 8 (mosaic, SZ centre), 9 (single, SZ centre)
for tab, stop, key in (("Table 7:", "Table 8:", "T7"), ("Table 8:", "Table 9:", "T8"), ("Table 9:", "Table 10:", "T9")):
    for r in rows(block(S, tab, stop)):
        if len(r) < 7 or val(r[1]) is None or val(r[4]) is None: P(f"  skipped short row in {key}: {r[:3]}"); continue
        m200 = val(r[1]); m500 = val(r[4])
        OUT["schrabback"].setdefault(r[0], {})[key] = dict(M200=m200["v"], sM200=m200["s"], M500=m500["v"], sM500=m500["s"], b500=val(r[5])["v"], raw500=r[4])
# ---------------- Chiu 2018 Table 1 (z) and Table 2 (R500 arcmin, M500, M_ICM, M_star, M_b)
for r in rows(block(C, "Table 1 :", "Table 2 :")):
    OUT["chiu2018"].setdefault(r[0], {})["z"] = float(r[1].replace("$", ""))
for r in rows(block(C, "Table 2 :", "Table 3 :")):
    d = OUT["chiu2018"].setdefault(r[0], {})
    if len(r) < 6 or any(val(x) is None for x in r[2:4]): P(f"  Chiu 2018 row not parsed: {r[:6]}"); continue
    ms = val(r[4])
    if ms is None: P(f"  Chiu 2018 {r[0]}: no M_star (kept; gas only)")
    d.update(R500_arcmin=float(r[1].replace("$", "")), M500=val(r[2])["v"] * 1e14, sM500=val(r[2])["s"] * 1e14, MICM=val(r[3])["v"] * 1e13,
             sMICM=val(r[3])["s"] * 1e13, Mstar=ms["v"] * 1e12 if ms else None, sMstar=ms["s"] * 1e12 if ms else None)
SB, CH = OUT["schrabback"], OUT["chiu2018"]
P(f"Schrabback 2021: {len(SB)} clusters; with T7 {sum('T7' in v for v in SB.values())}, T8 {sum('T8' in v for v in SB.values())}, T9 {sum('T9' in v for v in SB.values())}")
P(f"Chiu 2018: {len(CH)} clusters; with M_ICM {sum('MICM' in v for v in CH.values())}")
match = sorted(n for n in SB if n in CH and "MICM" in CH[n] and ("T7" in SB[n] or "T9" in SB[n]))
OUT["matched"] = match
P(f"matched (in Schrabback T7/T9 and Chiu 2018 Table 2): {len(match)}")
for n in sorted(SB):
    s = SB[n]; t = s.get("T7") or s.get("T9"); c = CH.get(n, {})
    P(f"  {n} z {s.get('z')} {s.get('kind')} M500WL {t['M500'] if t else None} +- {round(t['sM500'], 2) if t else None}  "
      + (f"Chiu z {c.get('z')} M500SZ {c.get('M500', 0) / 1e14:.2f} MICM {c.get('MICM', 0) / 1e13:.2f}e13 Mstar {(c.get('Mstar') or 0) / 1e12:.2f}e12" if c else "NOT in Chiu 2018"))
json.dump(OUT, open(os.path.join(HERE, "cag5_spt.json"), "w"), indent=1)
open(os.path.join(HERE, "extract.out"), "w").write("\n".join(LOG) + "\n")
