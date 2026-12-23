"""KMP3 step 1: the fresh discs of KMP2's count, with their widths, in three sets. Cuts as counted there (KMP1B's page; edge-on discs as in kmp2_check.py). Widths are stored; NO width is set beside crowding or beside the law here.
python3 -B -W ignore kmp3_make.py -> _external_data/kmp3/fresh.csv, kmp3_make.out"""
from kmp3_old import *; OUT.clear(); C = 299792.458
def cmb(ra, dec, cz): return cz + 369.8 * (B.unit(ra, dec) @ B.unit(np.array([167.94]), np.array([-6.93]))[0])
def viz(f):
    q = [l.rstrip("\n") for l in open(TOP + "/_external_data/kmp2/" + f) if not l.startswith("#") and l.strip()]; d = pd.DataFrame([l.split("\t") for l in q[3:]], columns=q[0].split("\t"))
    for c in d.columns:
        if c not in ("Name", "RAJ2000", "DEJ2000"): d[c] = pd.to_numeric(d[c].str.strip(), errors="coerce")
    return d
def main():
    a = B.atlas(); axyz = B.unit(a.ra, a.dec); tree = cKDTree(axyz); acz, d26 = a.cz.values, a.d26.values
    def partner(x, cz, rad, near=180., largest=True):
        x = np.asarray(x); k = np.full(len(x), -1); nb = np.zeros(len(x), bool)
        for i, l in enumerate(tree.query_ball_point(x, B.chord(max(rad, near)))):
            if not l: continue
            l = np.array(l); dv = abs(acz[l] - cz[i]); s = np.linalg.norm(axyz[l] - x[i], axis=1); c = (s <= B.chord(rad)) & ~(dv > 500)
            if c.any(): q = l[c]; k[i] = q[np.argmax(d26[q])] if largest else q[np.argmin(s[c])]; nb[i] = np.any((l != k[i]) & ~(dv > 1000) & (s <= B.chord(near)))
        return k, nb
    no = lambda *_: 0; S = [B.fashi(a, tree, log=no), B.alfalfa(a, tree, log=no), B.fashi(a, tree, 8, 15, log=no)]; used = set().union(*[set(d.k) for d in S]); f = pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv")); link = pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_alfalfa.csv")); link["AGC"] = link.AGCNr.astype(str).str.strip().str.lstrip("0"); h = B.tsv("alfalfa_a100_haynes2018.tsv")
    p = pd.DataFrame([l.split("\t")[:3] for l in open(B.P("real_research/data/alfalfa_a100_positions.tsv")) if not l.startswith("#") and l.strip()][3:], columns=["AGC", "r", "d"]); p["AGC"] = p.AGC.str.strip().str.lstrip("0"); sx = lambda s, m: (lambda q: m * np.where(q[0].str.startswith("-"), -1, 1) * (q[0].astype(float).abs() + q[1].astype(float) / 60 + q[2].astype(float) / 3600))(s.str.strip().str.split(r"[ :]+", expand=True)); p["ra_"], p["de_"] = sx(p.r, 15.), sx(p.d, 1.); h = h.merge(p[["AGC", "ra_", "de_"]], on="AGC")
    c1 = f[f.fashi_id.isin(B.NUM["calibrators_fashi_id"])]; c2 = h[h.AGC.isin(set(map(str, B.NUM["calibrators_alfalfa_agc"])))]; used |= set(partner(B.unit(c1.ra, c1.dec), c1.v_opt.values, 90)[0]) | set(partner(B.unit(c2.ra_, c2.de_), c2.Vhel.values, 60)[0]); used -= {-1}; say("atlas galaxies used already, calibrators too:", len(used))
    ff = pd.DataFrame(dict(rar=f.ra, der=f.dec, cz=f.v_opt, D=f.distance, lmhi=f.mass, W50=f.W_50, W20=f.W_20, rel=f.W_50_err / f.W_50, rel20=f.W_20_err / f.W_20, snr=f.snr, egas=f.mass_err, id=f.fashi_id)); both = ff.id.isin(link.FASHI_ID)
    g = viz("cf4_tf.tsv"); D = cmb(g._RA, g._DE, g.HRV) / 70; cf = pd.DataFrame(dict(rar=g._RA, der=g._DE, cz=g.HRV, D=D, lmhi=np.log10(2.356e5 * D ** 2 * 10 ** (.4 * (17.40 - g.m21))), W50=np.nan, W20=g.Wmx, rel=g.e_Wmx / g.Wmx, rel20=g.e_Wmx / g.Wmx, snr=99., egas=.06, id=np.arange(len(g))))
    al = h[h.HI == 1]; al = pd.DataFrame(dict(rar=al.ra_, der=al.de_, cz=al.Vhel, D=al.Dist, lmhi=al.logMHI, W50=al.W50, W20=al.W20, rel=al.e_W50 / al.W50, rel20=al.e_W50 / al.W50, snr=al.SNR, egas=.06, id=-1))
    def cut(d, take, lo, hi, rad, largest):
        d = d[np.isfinite(d[["rar", "der", "cz", "D", "lmhi", "rel"]]).all(axis=1) & (d.D >= 20) & (d.D <= 120) & (d.lmhi > 7) & (d.rel < .10) & (d.snr >= 10)].sort_values("rel", kind="stable").reset_index(drop=True); d["k"], d["nb"] = partner(B.unit(d.rar, d.der), d.cz.values, rad, largest=largest); d = d[(d.k >= 0) & ~d.k.isin(take)]; d = d.reset_index(drop=True); s = a.iloc[d.k.values].reset_index(drop=True); d["ra"], d["dec"], d["inc"] = s.ra, s.dec, B.tilt(s.ba.values)
        for c in ("ebv", "gr", "r0", "d26", "sersic", "good"): d[c] = s[c]
        d["rr"], d["w1"], d["off"] = s.r_sma50, s.flux_w1, 206265 * np.linalg.norm(B.unit(d.rar, d.der) - B.unit(d.ra, d.dec), axis=1); d["lms"] = B.logms(d.r0.values, d.gr.values, d.D.values); d["mb"], d["x"] = B.mbx(d.lms, d.lmhi)
        d = d[~d.k.duplicated() & (d.inc >= lo) & (d.inc <= hi) & d.good & (d.ebv < .15) & (d.mb >= 9) & (d.mb <= 11.5) & ~d.nb]; return d.reset_index(drop=True)
    one = cut(ff[both], used, 45, 80, 90, True); lk = link.drop_duplicates("FASHI_ID").set_index("FASHI_ID").AGC; one["AGC"] = one.id.map(lk); ha = h.drop_duplicates("AGC").set_index("AGC"); one["WA50"], one["WA20"] = one.AGC.map(ha.W50), one.AGC.map(ha.W20)
    left = cut(al, used | set(one.k), 45, 80, 30, False); edge = cut(ff, used, 80.000001, 90.1, 90, True); t2 = used | set(one.k) | set(left.k); cfa = cut(cf, t2, 45, 80, 30, False); cfb = cut(cf, used | set(edge.k), 80.000001, 90.1, 30, False); cf_ = pd.concat([cfa, cfb], ignore_index=True)
    one["set"], edge["set"], cf_["set"] = "one", "edge", "cf4"; t = pd.concat([one, edge, cf_], ignore_index=True); assert not t.k.duplicated().any() and not t.k.isin(used).any(); say("fresh discs: FASHI sources ALFALFA lists too", len(one), "(counted 2,621); edge-on FASHI", len(edge), "(2,014); Cosmicflows-4", len(cfa), "+", len(cfb), "(442 + 187, there after 62 ALFALFA ones); together", len(t))
    say("left out as too few: ALFALFA", len(left)); say("W20 missing or under W50:", {s: int((~(q.W20 >= q.W50)).sum()) for s, q in t[t.set != "cf4"].groupby("set")}); t = t.drop(columns=["good", "nb"]); os.makedirs(TOP + "/_external_data/kmp3", exist_ok=True); t.to_csv(TOP + "/_external_data/kmp3/fresh.csv", index=False); say("middle distance, mass, tilt by set:", t.groupby("set")[["D", "mb", "inc", "snr"]].median().round(2).to_dict("index")); open(HERE + "/kmp3_make.out", "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main()
