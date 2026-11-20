#!/usr/bin/env python3
"""CAG2 extraction: per-cluster lensing masses and measured gas masses from the papers' own LaTeX tables (and one VizieR table).
    python3 -I cag2_extract.py <dir with src_* and hscxxl_table2.tsv>    -> cag2_samples.json, extract.out
Units as published (h70, 1e14 M_sun, Mpc). No model is evaluated here."""
import os, re, sys, json, math
D = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
def rd(*p): return open(os.path.join(D, *p), encoding="latin-1").read()
NUM = r"[-+]?\d+\.?\d*"
def val(cell):
    """'$a^{+b}_{-c}$' or '$a\\pm b$' or 'a' -> (a, mean err) ; '--' / nodata -> None"""
    c = cell.strip().replace("$", "").replace("\\,", "").replace(" ", "")
    if c in ("--", "", "\\nodata") or "nodata" in c: return None
    m = re.match(rf"\(?({NUM})\^\{{\+?({NUM})\}}_\{{-?({NUM})\}}\)?(?:\\times10\^\{{(\d+)\}})?", c)
    if m:
        s = 10 ** int(m.group(4)) if m.group(4) else 1.0
        return float(m.group(1)) * s, 0.5 * (float(m.group(2)) + float(m.group(3))) * s
    m = re.match(rf"\(?({NUM})_\{{-({NUM})\}}\^\{{\+({NUM})\}}\)?(?:\\times10\^\{{(\d+)\}})?", c)
    if m:
        s = 10 ** int(m.group(4)) if m.group(4) else 1.0
        return float(m.group(1)) * s, 0.5 * (float(m.group(2)) + float(m.group(3))) * s
    m = re.match(rf"({NUM})\\pm({NUM})", c)
    if m: return float(m.group(1)), float(m.group(2))
    m = re.match(rf"<?({NUM})$", c)
    if m: return float(m.group(1)), None
    raise ValueError(cell)
def rows(tex):
    out = []
    for ln in tex.split("\n"):
        ln = ln.split("%")[0] if not ln.strip().startswith("%") else ""
        if "&" not in ln or "colhead" in ln or "multicolumn" in ln: continue
        out.append([c.strip() for c in ln.replace("\\\\", "").split("&")])
    return out
def key(name):
    n = name.replace("~", " ").replace("$", "").replace("^\\star", "").strip()
    n = re.sub(r"\s+", "", n); n = n.replace("Abell", "A").replace("MACSJ", "MACS").replace("RXJ", "RXJ")
    m = re.match(r"^A0*(\d+)([NS]?)", n)
    if m: return "A" + m.group(1) + m.group(2)
    m = re.match(r"^([A-Za-z]+)(\d{4})", n)
    k = (m.group(1).upper() + m.group(2)) if m else n
    return {"MACS1532": "RXJ1532"}.get(k, k)   # AMENDMENTS A1: same cluster
OUT = {}
# ---------------- S1 LoCuSS (Mulroy et al. 2019)
smp = {r[0]: r for r in rows(rd("src_1901.11276", "sr_sample_table.tex")) if len(r) == 7 and re.match(r"^[A-Z]", r[0]) and r[0] != "Name"}
obs = {r[0]: r for r in rows(rd("src_1901.11276", "sr_obs_table.tex")) if len(r) == 10 and re.match(r"^[A-Z]", r[0]) and r[0] != "Name"}
S1 = []
for n, r in smp.items():
    o = obs.get(n)
    if o is None: continue
    mwl = val(r[5]); mg = val(o[3]); lk = val(o[8])
    if not mwl or not mg: continue
    S1.append(dict(name=n, z=float(r[3]), M_lens=mwl[0], e_lens=mwl[1], Mgas=mg[0], e_gas=mg[1], LK=(lk[0] if lk else None), ap="r500WL"))
P(f"S1 LoCuSS: {len(smp)} sample rows, {len(obs)} observable rows, {len(S1)} with M_WL and M_gas; with L_K,tot {sum(c['LK'] is not None for c in S1)}")
OUT["S1"] = S1
# ---------------- S2 CCCP (Mahdavi et al. 2013), z from their table 1
t1 = {r[0].strip(): float(r[3]) for r in rows(rd("src_1210.3689", "table1.tex")) if len(r) >= 10 and re.match(r"^\s*[A-Z0-9]", r[0])}
S2 = []
for r in rows(rd("src_1210.3689", "table2.tex")):
    if len(r) < 10 or not re.match(r"^[A-Z0-9]", r[0].strip()): continue
    n = r[0].strip(); r5 = val(r[1]); mwl = val(r[2]); mg = val(r[3]); k0 = val(r[5]) if r[5] else None
    db = r[7].replace("$", "").replace("<", "").strip()
    if n not in t1 or not mwl or not mg: P(f"  S2 skip {n}"); continue
    S2.append(dict(name=n, key=key(n), z=t1[n], r500=r5[0], M_lens=mwl[0], e_lens=mwl[1], Mgas=mg[0], e_gas=mg[1], K0=(k0[0] if k0 else None),
                   DBCG_kpc=(float(db) if re.match(NUM + "$", db) else None), ap="r500WL"))
P(f"S2 CCCP: {len(S2)} clusters (table 1 z for {len(t1)})")
OUT["S2"] = S2
# ---------------- S2p CCCP projected (Hoekstra et al. 2015), matched to S2 by key for the gas
T = rd("src_1502.01883", "cal.tex"); i = T.index("Weak lensing mass estimates for the CCCP sample\\label{tab:masses}"); j = T.index("\\end{tabular}", i)
s2k = {c["key"]: c for c in S2}; S2p = []
zH = {}
k0 = T.index("Basic information for the CCCP clusters"); k1 = T.index("\\end{tabular}", k0)
for r in rows(T[k0:k1]):
    if len(r) > 3 and re.match(NUM + "$", r[2].strip()): zH[key(r[1])] = float(r[2])
for r in rows(T[i:j]):
    if len(r) < 11 or r[0].startswith("(") or r[0] == "name": continue
    k = key(r[0]); m05 = val(r[2]); m10 = val(r[3])
    if k not in s2k: P(f"  S2p no gas for {r[0]} ({k})"); continue
    g = s2k[k]; S2p.append(dict(name=r[0].replace("~", " "), key=k, z=zH.get(k, g["z"]), z_M13=g["z"], r500=g["r500"], Mgas=g["Mgas"], e_gas=g["e_gas"],
                                Mp05=m05[0], e_p05=m05[1], Mp10=m10[0], e_p10=m10[1], M500_NFW_H15=val(r[10])[0]))
P(f"S2p CCCP projected (H15): {len(S2p)} clusters matched to Mahdavi gas")
OUT["S2p"] = S2p
# ---------------- S3 CLASH: Donahue 2014 Chandra HSE table + Umetsu 2016 tables 1-2
T = rd("src_1405.7876", "xray_clash.tex"); i = T.index("Chandra HSE Masses"); j = T.index("\\enddata", i)
cx = {}
for r in rows(T[i:j]):
    if len(r) < 13 or not re.match(r"^[A-Z]", r[0].strip()): continue
    nm = r[0].strip(); flag = "*" in nm
    f = [None if x.strip() in ("", "\\nodata") or "<" in x else float(re.sub(r"[^0-9.eE+-]", "", x.split("\\")[0])) for x in r[1:13]]
    cx[key(nm.replace("*", ""))] = dict(name=nm, flag=flag, r2500=f[4], e_r2500=f[5], M2500X=f[6], fg2500=f[8], e_fg=f[9], r500X=f[10],
                                        hi_mag=False)
# high-magnification subsample = rows after the \hline in the Chandra table
hm = T[i:j].split("\\hline")[-1]
for r in rows(hm):
    if r and re.match(r"^[A-Z]", r[0].strip()): cx[key(r[0].strip())]["hi_mag"] = True
U1 = rd("src_1507.04385", "table1.tex"); U2 = rd("src_1507.04385", "table2.tex"); U3 = rd("src_1507.04385", "table3.tex")
uz = {key(r[0]): float(r[1].replace("$", "")) for r in rows(U1) if len(r) >= 6 and re.match(r"^\$?\d", r[1].strip())}
uc = {key(r[0]): (val(r[1]), val(r[2])) for r in rows(U2) if len(r) >= 4 and re.match(r"^\$", r[1].strip())}
u3 = {key(r[0]): (val(r[1]), val(r[3])) for r in rows(U3) if len(r) >= 8 and re.match(r"^\$", r[1].strip())}
S3 = []
for k, x in cx.items():
    if k not in uc: P(f"  S3 no Umetsu NFW for {x['name']} ({k})"); continue
    drop = x["flag"] or x["fg2500"] is None or x["e_fg"] is None or x["e_fg"] / x["fg2500"] > 0.5
    (m200, em200), (c200, ec200) = uc[k]
    S3.append(dict(name=x["name"], key=k, z=uz[k], r2500X=x["r2500"], r500X=x["r500X"], Mgas2500=x["fg2500"] * x["M2500X"], e_gas=x["fg2500"] * x["M2500X"] * x["e_fg"] / x["fg2500"],
                   M200c=m200, e_M200c=em200, c200c=c200, e_c200c=ec200, M2500_U16=u3[k][0][0], M500_U16=u3[k][1][0], e_M2500_U16=u3[k][0][1], e_M500_U16=u3[k][1][1],
                   hi_mag=x["hi_mag"], dropped=bool(drop), ap="r2500X"))
P(f"S3 CLASH: {len(cx)} Chandra rows, {len(S3)} with Umetsu NFW; dropped by the frozen rule: {[c['name'] for c in S3 if c['dropped']]}")
OUT["S3"] = S3
# ---------------- S4 XXL: Eckert 2016 table 3 + HSC-XXL (Umetsu et al. 2020, VizieR)
ek = {}
for r in rows(rd("src_1512.03814", "table3.tex")):
    m = re.match(r"XLSSC\s*(\d+)", r[0].strip())
    if not m or len(r) < 7: continue
    ek[int(m.group(1))] = dict(z=float(r[1]), T=val(r[2])[0], r500MT_kpc=val(r[3])[0], Mgas500=val(r[4])[0] / 1e14, e_gas=val(r[4])[1] / 1e14, fgas_tab=val(r[6])[0])
hdr = None; hs = {}
for ln in open(os.path.join(D, "hscxxl_table2.tsv")):
    if ln.startswith("#") or not ln.strip(): continue
    p = ln.rstrip("\n").split("\t")
    if hdr is None: hdr = [h.strip() for h in p]; continue
    if p[0].strip().startswith("-") or not p[1].strip().isdigit(): continue
    d = dict(zip(hdr, [x.strip() for x in p]))
    try: hs[int(d["XLSSC"])] = dict(z=float(d["z"]), M200=float(d["M200"]), e_M200=float(d["e_M200"]), c200=float(d["c200"]), M500=float(d["M500"]), e_M500=float(d["e_M500"]), SN=float(d["S/N"]))
    except ValueError: pass
S4 = []
for n, e in sorted(ek.items()):
    if n not in hs: continue
    h = hs[n]; S4.append(dict(name=f"XLSSC {n:03d}", z=e["z"], z_hsc=h["z"], r500MT=e["r500MT_kpc"] / 1e3, Mgas=e["Mgas500"], e_gas=e["e_gas"], fgas_tab=e["fgas_tab"],
                              M200c=h["M200"], e_M200c=h["e_M200"], c200c=h["c200"], M500_HSC=h["M500"], e_M500_HSC=h["e_M500"], SN=h["SN"], ap="r500MT"))
P(f"S4 XXL: Eckert rows {len(ek)}, HSC-XXL rows {len(hs)}, matched {len(S4)}")
OUT["S4"] = S4
OUT["_ek_all"] = [dict(n=n, **e) for n, e in sorted(ek.items())]
json.dump(OUT, open(os.path.join(HERE, "cag2_samples.json"), "w"), indent=1)
open(os.path.join(HERE, "extract.out"), "w").write("\n".join(LOG) + "\n")
