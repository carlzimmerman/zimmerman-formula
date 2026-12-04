#!/usr/bin/env python3
"""KIL1 sources: every number and lane word the isolation-leakage note quotes, read from the source lanes' committed
json / out / RESULT / DEPARTURES / FROZEN_CRITERIA files (and the context files FROZEN_CRITERIA.md section 1 names).

Stdlib only. Run as `python3 -I -B KIL1_sources.py` from the repository root; prints a JSON dict with keys
  values  {fact_id: float}     numbers (json by key; out / md by regex)
  words   {fact_id: str}       lane words, exactly as the lanes print them
  wsrc    {fact_id: path}      the file in which each word must appear verbatim (audit A4)
  text    {fact_id: str}       short quoted strings (definitions, a verbatim rule)
  commits {fact_id: str}       criteria / result commits (git log; origin/main and HEAD)
  sources {path: sha256}       every file read, repository-relative
`facts(root)` returns the same dict. No value is typed in. Bookkeeping only; interprets nothing; no new measurement.
DRAFT, NOT PUBLISHED. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, json, os, re, subprocess

C3 = "closure_2026_12_03/"
KSI1 = C3 + "KSI1_kids_spectroscopic_isolation/"
KSY1 = C3 + "KSY1_kids_outer_systematics/"
KSI2 = C3 + "KSI2_where_the_gap_lives/"
ISO1 = C3 + "ISO1_g11a_isolation_selection/RESULT.md"
CRL1 = C3 + "CRL1_correlated_component_g11a/RESULT.md"
TAE1 = C3 + "TAE1_turnaround_edge_g11a/RESULT.md"
LTP1 = "closure_2026_11_19/LTP1_late_type_lensing_prediction/PREDICTION.md"
FBL1REC = C3 + "FBL1_form_b_lensing_note/FBL1_record.json"
KIT = "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/"
REVIEW = KIT + "REVIEW_INDEPENDENT.md"
COUNT = KIT + "KIL1_count_overlap.json"
SOURCES = [KSI1 + f for f in ("ksi1.json", "RESULT.md", "DEPARTURES.md", "FROZEN_CRITERIA.md")] + \
          [KSY1 + f for f in ("ksy1.json", "ksy1.out", "ksy1_perbin.out", "ksy1_stage_recheck.json", "ksy1_t2_d6.json",
                              "RESULT.md", "DEPARTURES.md", "FROZEN_CRITERIA.md")] + \
          [KSI2 + f for f in ("ksi2.json", "RESULT.md", "FROZEN_CRITERIA.md")] + \
          [ISO1, CRL1, TAE1, LTP1, FBL1REC, REVIEW, COUNT]
LANES = {"KSI1": KSI1, "KSY1": KSY1, "KSI2": KSI2}
NUM = r"[+-]?\d+(?:\.\d+)?"
FT = ("canonical", "alt")


def _one(text, pat, g=1, flags=re.S):
    m = re.search(pat, " ".join(text.split()), flags)          # whitespace (line wraps) collapsed
    if not m:
        raise KeyError(f"pattern not found: {pat!r}")
    return m.group(g)


def _m(text, pat):
    m = re.search(pat, " ".join(text.split()))
    if not m:
        raise KeyError(f"pattern not found: {pat!r}")
    return m


def _int(s):
    return float(s.replace(",", ""))


def facts(root):
    raw = {}
    def R(rel):
        if rel not in raw:
            raw[rel] = open(os.path.join(root, rel), "rb").read()
        return raw[rel].decode("utf-8")
    J = lambda rel: json.loads(R(rel).replace("NaN", "null"))
    V, W, WS, T = {}, {}, {}, {}

    # ------------------------------------------------------------------ KSI1 (DESI DR1 spectroscopic test)
    d = J(KSI1 + "ksi1.json")
    for k in ("W10", "matched_any", "M", "C", "S_sat", "I", "C_vetoed"):
        V[f"ksi1.n.{k}"] = float(d["sets"][k])
    for ft in FT:
        r = d["readings"][ft]
        for s in ("M", "C", "I", "null"):
            V[f"ksi1.{ft}.{s}.g1m"] = r[s]["G1M"]["logA"]
            V[f"ksi1.{ft}.{s}.g1m_sig"] = r[s]["G1M"]["nsig"]
        for s in ("M", "C", "I"):
            for grp in ("G100", "G200", "G300"):
                V[f"ksi1.{ft}.{s}.{grp}_sig"] = r[s][grp]["nsig"]
        for s in ("C", "I"):
            V[f"ksi1.{ft}.D{s}"] = r[f"Delta_{s}"]["G1M"]
            V[f"ksi1.{ft}.D{s}_sig"] = r[f"Delta_{s}"]["sigma_G1M"]
        V[f"ksi1.{ft}.null.delta"] = d["checks"][f"null|{ft}"]["delta"]
        V[f"ksi1.{ft}.null.sigma"] = d["checks"][f"null|{ft}"]["sigma"]
        W[f"ksi1.word.{ft}"] = d["words"][ft]; WS[f"ksi1.word.{ft}"] = KSI1 + "RESULT.md"
        W[f"ksi1.would.{ft}"] = d["words_if_checks_passed"][ft]; WS[f"ksi1.would.{ft}"] = KSI1 + "RESULT.md"
    b = d["checks"]["bite"]
    V["ksi1.bite.ratio"], V["ksi1.bite.sigma"], V["ksi1.bite.z"], V["ksi1.bite.n"] = b["ratio"], b["sigma"], b["z"], float(b["n_sat"])
    V["ksi1.k2.per_cell"] = d["checks"]["ksy1_stage"]["K2"]["vs_meanR_max_rel"]
    t = R(KSI1 + "FROZEN_CRITERIA.md")
    V["ksi1.rule.floor"] = _int(_one(t, r"if I holds fewer than ([0-9,]+) lenses"))
    V["ksi1.rule.gap"] = float(_one(t, r"2 sigma_Delta >= (" + NUM + r") dex"))
    V["ksi1.rule.bite_z"] = float(_one(t, r"> 1 at >= (\d+) sigma"))
    V["ksi1.rule.kms"] = float(_one(t, r"c / \(1 \+ z_lens\) <= (\d+) km/s"))
    V["ksi1.rule.rp"] = float(_one(t, r"a projected separation < (\d+) Mpc"))
    V["ksi1.rule.dlogm"] = float(_one(t, r"LOGMSTAR >= LOGMSTAR_lens - (\d+)"))
    V["ksi1.rule.arcsec"] = float(_one(t, r"within (" + NUM + r") arcsec that has a spectroscopic"))
    V["ksi1.cfg519_leak"] = float(_one(t, r"leaked-satellite fraction of (" + NUM + r")"))
    t = R(KSI1 + "RESULT.md")
    V["ksi1.pct_vetoed"] = float(_one(t, r"centrals \((\d+) %\) fail B21's own isolation rule"))
    T["ksi1.caveat.rmag"] = _one(t, r"- This holds for the DESI-matched lenses: (r < [0-9.]+), KiDS-N")
    t = R(KSI1 + "DEPARTURES.md")
    V["ksi1.dep.k2_pct"] = float(_one(t, r"to 2 %\. It reads (" + NUM + r") %"))
    V["ksi1.dep.w10_bin1_snr_min"] = float(_one(t, r"At G1M the W10 profile is at least (\d+) sigma positive"))
    t = R(KSI1 + "RESULT.md")
    V["ksi1.result.dropdex"] = float(_one(t, r"The (" + NUM + r") dex drop is about three"))

    # ------------------------------------------------------------------ KSY1 (isolation ladder, measurement checks)
    d = J(KSY1 + "ksy1.json")
    for ft in FT:
        t4 = d["T4"][ft]
        g = t4["W10"]["grade"]["G1M"]
        V[f"ksy1.{ft}.W10.g1m"], V[f"ksy1.{ft}.W10.g1m_sig"] = g["logA"], g["nsig"]
        V[f"ksy1.{ft}.W10.chi2"] = t4["W10"]["grade"]["chi2"]
        for r in ("f20", "f30", "HF"):
            g = t4[r]["grade"]["G1M"]
            V[f"ksy1.{ft}.{r}.g1m"], V[f"ksy1.{ft}.{r}.g1m_sig"] = g["logA"], g["nsig"]
            V[f"ksy1.{ft}.{r}.D"], V[f"ksy1.{ft}.{r}.D_sig"] = t4[r]["Delta_G1M"], t4[r]["sigma_Delta_G1M"]
            V[f"ksy1.{ft}.{r}.rmean"] = t4[r]["r_G1M_mean"]
        a = t4["HF"]["additive_D2"]["grade"]
        for grp in ("G100", "G200", "G300", "G1M", "G3M"):
            V[f"ksy1.{ft}.HFadd.{grp}"], V[f"ksy1.{ft}.HFadd.{grp}_sig"] = a[grp]["logA"], a[grp]["nsig"]
        V[f"ksy1.{ft}.HFadd.chi2"], V[f"ksy1.{ft}.HFadd.p"] = a["chi2"], a["p"]
        a = t4["f30"]["additive_D2"]["grade"]
        V[f"ksy1.{ft}.f30add.chi2"], V[f"ksy1.{ft}.f30add.p"] = a["chi2"], a["p"]
        V[f"ksy1.{ft}.null.D"] = d["checks"][f"null_twin|{ft}"]["Delta"]
        V[f"ksy1.{ft}.null.sigma"] = d["checks"][f"null_twin|{ft}"]["sigma"]
        V[f"ksy1.{ft}.t3.g1m"] = d["T3"][ft]["grade"]["G1M"]["logA"]
        V[f"ksy1.{ft}.t3.g1m_sig"] = d["T3"][ft]["grade"]["G1M"]["nsig"]
        for key, wk in (("lane", "lane"), ("T4", "T4"), ("T3", "T3")):
            W[f"ksy1.word.{key}.{ft}"] = d["words"][ft][wk]; WS[f"ksy1.word.{key}.{ft}"] = KSY1 + "RESULT.md"
    for grp in ("G1M", "G3M"):
        for who in ("record", "B21"):
            x = d["T1"][grp][who]
            V[f"ksy1.t1.{grp}.{who}.chi2"], V[f"ksy1.t1.{grp}.{who}.n"], V[f"ksy1.t1.{grp}.{who}.p"] = x["chi2"], float(x["n"]), x["p"]
            V[f"ksy1.t1.{grp}.{who}.amp"], V[f"ksy1.t1.{grp}.{who}.amp_sig"] = x["amp"], x["sigma"]
            W[f"ksy1.t1.{grp}.{who}.word"] = x["word"]; WS[f"ksy1.t1.{grp}.{who}.word"] = KSY1 + "RESULT.md"
    for ft in FT:
        W[f"ksy1.word.T2frozen.{ft}"] = d["words"][ft]["T2"]; WS[f"ksy1.word.T2frozen.{ft}"] = KSY1 + "RESULT.md"
        V[f"ksy1.t2frozen.{ft}.frand"] = d["T2"][ft]["f_rand"]
        V[f"ksy1.t2frozen.{ft}.amp"], V[f"ksy1.t2frozen.{ft}.sigma"] = d["T2"][ft]["amp_G1M"], d["T2"][ft]["sigma"]
    V["ksy1.t3.ratio_g1m"] = d["T3"]["ratio_median"]["G1M"]
    V["ksy1.t0.Q"], V["ksy1.t0.Q_sig"] = d["T0"]["Q_pooled"], d["T0"]["sigma_Q_pooled"]
    V["ksy1.t0.ratio_g1m"], V["ksy1.t0.ratio_inner"] = d["T0"]["ratio_G1M_mean"], d["T0"]["ratio_I_mean"]
    t = R(KSY1 + "ksy1.out")
    for r in ("W10", "f20", "f30", "HF"):
        V[f"ksy1.n.{r}"] = _int(_one(t, r"ISO1 build \[" + r + r"\]: lenses ([0-9,]+)"))
    t = R(KSY1 + "ksy1_perbin.out")
    for m in re.finditer(r"bin (\d) (f30|HF): N\s+(\d+)/(\d+); ESD ratio summed over G1M (" + NUM + r") \+- (" + NUM +
                         r"); over inner I (" + NUM + r") \+- (" + NUM + r")", t):
        k = f"ksy1.bin{m.group(1)}.{m.group(2)}"
        V[k + ".n"], V[k + ".nW10"] = float(m.group(3)), float(m.group(4))
        V[k + ".g1m"], V[k + ".g1m_sig"], V[k + ".in"], V[k + ".in_sig"] = (float(m.group(i)) for i in (5, 6, 7, 8))
    if not all(f"ksy1.bin{i}.HF.g1m" in V for i in (1, 2, 3, 4)):
        raise KeyError("per-bin rows missing")
    d = J(KSY1 + "ksy1_stage_recheck.json")
    V["ksy1.k2.stacked"] = d["K2"]["stack_vs_meanR_max_rel"]
    V["ksy1.k2.per_cell"] = d["K2"]["staging_per_cell_vs_meanR"]
    d = J(KSY1 + "ksy1_t2_d6.json")
    for ft in FT:
        x = d["T2prime"][ft]
        V[f"ksy1.t2.{ft}.amp"], V[f"ksy1.t2.{ft}.sigma"], V[f"ksy1.t2.{ft}.gap"], V[f"ksy1.t2.{ft}.frand"] = x["amp_G1M"], x["sigma"], x["gap_G1M"], x["f_rand"]
        W[f"ksy1.t2.word.{ft}"] = x["word"]; WS[f"ksy1.t2.word.{ft}"] = KSY1 + "RESULT.md"
    V["ksy1.t2.d6a.chi2"], V["ksy1.t2.d6a.n"], V["ksy1.t2.d6a.p"] = d["D6a"]["chi2"], float(d["D6a"]["n"]), d["D6a"]["p"]
    V["ksy1.HF.rsub"], V["ksy1.HF.rsub_sig"] = d["info_rsub_HF"]["mean_r_G1M_subtracted"], d["info_rsub_HF"]["sigma"]
    t = R(KSY1 + "RESULT.md")
    W["ksy1.word.frozen"] = _one(t, r"\*\*Frozen code:\*\* reads (NO VERDICT)"); WS["ksy1.word.frozen"] = KSY1 + "RESULT.md"
    V["ksy1.model_up_dex"] = float(_one(t, r"the model is higher at 0\.5-1\.1 Mpc \((" + NUM + r") dex"))
    V["ksy1.result.hosted_pct"] = float(_one(t, r"Those are (\d+) % of B21's isolated sample"))
    V["ksy1.result.drop_sig"] = float(_one(t, r"\*\*-0\.179 \+- 0\.026 \((" + NUM + r") s\)\*\*"))
    t = R(KSY1 + "DEPARTURES.md")
    V["ksy1.dep.k2_stack_pct"] = float(_one(t, r"evaluates K2 on the stacked bin \(sums over the [0-9,]+ planted lenses\): (" + NUM + r") % at most"))
    V["ksy1.dep.k2_cell_pct"] = float(_one(t, r"One cell reached (" + NUM + r") %"))
    V["ksy1.dep.n_cells"] = _int(_one(t, r"per lens and bin cell: ([0-9,]+) cells"))
    t = R(KSY1 + "FROZEN_CRITERIA.md")
    V["ksy1.rule.k2_tol_pct"] = float(_one(t, r"weighted mean R to\s+(\d+) %"))
    V["ksy1.b21_trusted_mpc"] = float(_one(t, r"trusted to about (" + NUM + r") Mpc"))
    V["ksy1.rule.nsig_line"] = float(_one(t, r"Delta_HF < -(\d) sigma_Delta \|"))

    # ------------------------------------------------------------------ KSI2 (where the gap lives)
    d = J(KSI2 + "ksi2.json")
    for sp in ("SKY", "BRIGHT", "ZED"):
        x = d["splits"][sp]
        T[f"ksi2.{sp}.h1"], T[f"ksi2.{sp}.h2"] = x["half1"], x["half2"]
        V[f"ksi2.{sp}.n1"], V[f"ksi2.{sp}.n2"] = float(x["n1"]), float(x["n2"])
        for ft in FT:
            y = x[ft]
            for h in ("half1", "half2"):
                V[f"ksi2.{sp}.{ft}.{h}.g1m"] = y[h]["G1M"]["logA"]
                V[f"ksi2.{sp}.{ft}.{h}.g1m_sig"] = y[h]["G1M"]["nsig"]
            V[f"ksi2.{sp}.{ft}.D"], V[f"ksi2.{sp}.{ft}.D_sig"] = y["Delta_G1M"], y["sigma_G1M"]
            W[f"ksi2.word.{sp}.{ft}"] = y["word"]; WS[f"ksi2.word.{sp}.{ft}"] = KSI2 + "RESULT.md"
    t = R(KSI2 + "FROZEN_CRITERIA.md")
    V["ksi2.rule.min_half"] = _int(_one(t, r"every half holds at least ([0-9,]+) lenses"))
    V["ksi2.rule.null_n"] = float(_one(t, r"Delta must be within (\d) sigma of 0"))
    for ft in FT:
        V[f"ksi2.null.{ft}.D"], V[f"ksi2.null.{ft}.sigma"] = d["checks"][f"null|{ft}"]["delta"], d["checks"][f"null|{ft}"]["sigma"]

    # ------------------------------------------------------------------ context: ISO1, CRL1, TAE1, LTP1, FBL1
    t = R(ISO1)
    T["iso1.b21_rule"] = _one(t, r"verbatim:\*\* \"(In short: [^\"]+)\"")
    V["iso1.n_iso"] = _int(_one(t, r"W10 isolates ([0-9,]+) lenses"))
    V["iso1.pct_iso"] = float(_one(t, r"W10 isolates [0-9,]+ lenses \((" + NUM + r") %\)"))
    V["iso1.n_parent"] = _int(_one(t, r"parent selection of ([0-9,]+) lenses"))
    V["iso1.n_b21"] = _int(_one(t, r"The isolated sample holds ([0-9,]+) galaxies"))
    V["iso1.W"] = float(_one(t, r"- W = (\d+) Mpc\."))
    V["iso1.f20"], V["iso1.f30"] = (float(x) for x in _m(t, r"\|dchi\| < (\d+) and < (\d+) Mpc").groups())
    m = _m(t, r"Lens cuts: r < (\d+), (" + NUM + r") < z < (" + NUM + r"), unmasked, log M\* < (\d+)")
    V["iso1.cut.r"], V["iso1.cut.zlo"], V["iso1.cut.zhi"], V["iso1.cut.logm"] = (float(x) for x in m.groups())
    T["iso1.w10_rule"] = _one(t, r"`(no pool galaxy with log M\* > log M\*_lens - 1 within 3 Mpc transverse and \|dchi\| < W)`")
    T["iso1.calib"] = _one(t, r"(calibrated the window to B21's isolated fraction)")
    V["iso1.lephare_dex"] = float(_one(t, r"LePhare masses \+ (" + NUM + r") dex"))
    for ft, mk in (("canonical", "**Canonical**"), ("alt", "**Alt**")):
        sub = t[t.index(mk):]
        for when in ("before", "after"):
            m = _m(sub, r"\| CENTRAL \| " + when + r" \|(?: [^|]+ \|){3} \*\*(" + NUM + r") \(")
            V[f"iso1.{ft}.central_{when}.g1m"] = float(m.group(1))
    m = _m(t, r"\| host-free \(old input\) \| [0-9,]+ \| (" + NUM + r"e\d+) Msun")
    V["iso1.excess_mb.HF"] = float(m.group(1))
    m = _m(t, r"\| \*\*isolated W10 \(new input\)\*\* \| \*\*[0-9,]+\*\* \| \*\*(" + NUM + r"e\d+) Msun")
    V["iso1.excess_mb.W10"] = float(m.group(1))
    V["iso1.b21_accuracy_pct"] = float(_one(t, r"B21 states its sample is about (\d+) % accurate"))
    m = _m(t, r"\*\*G11a with isolation-conditioned inputs: (FAILS) \(canonical\) / (FAILS) \(alt\)")
    W["iso1.word.canonical"], W["iso1.word.alt"] = m.group(1), m.group(2); WS["iso1.word.canonical"] = WS["iso1.word.alt"] = ISO1
    t = R(CRL1)
    W["crl1.word"] = _one(t, r"\| \*\*Word\*\* \| \*\*([A-Z0-9a-z ]+)\*\* \|"); WS["crl1.word"] = CRL1
    t = R(TAE1)
    W["tae1.word"] = _one(t, r"# TAE1 result: ([A-Za-z0-9 ]+) \(canonical / alt\)"); WS["tae1.word"] = TAE1
    W["tae1.frozen"] = _one(t, r"\*\*Frozen word: (NO VERDICT) on both footings"); WS["tae1.frozen"] = TAE1
    t = R(LTP1)
    m = _m(t, r"at least (" + NUM + r") dex more massive within the lens's own outermost\s+measured radius R_h = min\((\d+) Mpc, "
                  r"sqrt\(G M_b / (1e-15) m/s\^2\)\) and \|Delta chi\| < (\d+) Mpc\)")
    V["hf.dex"], V["hf.rh_cap"], V["hf.gfloor"], V["hf.dchi"] = (float(x) for x in m.groups())
    m = _m(t, r"canonical a0 = (" + NUM + r"e-\d+) m/s\^2; alt a0 = (" + NUM + r"e-\d+) m/s\^2")
    V["a0.canonical"], V["a0.alt"] = float(m.group(1)), float(m.group(2))
    T["fbl1.doi"] = json.loads(R(FBL1REC))["doi"]
    t = R(REVIEW)
    V["review.z"] = float(_one(t, r"h 0\.7, z = (" + NUM + r"), typical of the r < 19\.5 matched lenses"))
    V["review.x_w10"] = float(_one(t, r"KSI1's cylinder is about \*\*(" + NUM + r") x\*\* W10's"))
    V["review.x_b21"] = float(_one(t, r"about 750 Mpc\^3 physical, about \*\*(" + NUM + r") x\*\*"))
    d = json.loads(R(COUNT))
    if d["label"] != "counted for this note, not a lane number":
        raise KeyError("count label")
    for k in ("n_W10", "n_HF", "n_f20", "n_f30", "HF_and_f30", "HF_not_f30", "HF_and_f20", "HF_not_f20"):
        V[f"count.{k}"] = float(d[k])

    # ------------------------------------------------------------------ commits (git log; the ledger's definition)
    C = {}
    def first_add(ref, rel):
        out = subprocess.run(["git", "-C", root, "log", ref, "--diff-filter=A", "--format=%h", "--", rel],
                             capture_output=True, text=True).stdout.split()
        return out[-1][:10] if out else "none"
    for lid, d_ in LANES.items():
        for kind, fn in (("crit", "FROZEN_CRITERIA.md"), ("res", "RESULT.md")):
            C[f"{lid}.{kind}"] = first_add("origin/main", d_ + fn)
            C[f"{lid}.{kind}_local"] = first_add("HEAD", d_ + fn)
    def last(ref, rel):
        out = subprocess.run(["git", "-C", root, "log", "-1", ref, "--format=%h", "--", rel], capture_output=True, text=True).stdout.split()
        return out[0][:10] if out else "none"
    C["KSI1.corr"] = last("origin/main", KSI1 + "RESULT.md")
    C["KSI1.corr_local"] = last("HEAD", KSI1 + "RESULT.md")
    C["review"] = last("HEAD", REVIEW)

    for rel in set(WS.values()):
        R(rel)                                                      # every word's file is hashed too
    src = {rel: hashlib.sha256(raw[rel]).hexdigest() for rel in sorted(raw)}
    missing = [s for s in SOURCES if s not in src]
    if missing:
        raise KeyError(f"declared sources not read: {missing}")
    return dict(values=V, words=W, wsrc=WS, text=T, commits=C, sources=src)


if __name__ == "__main__":
    print(json.dumps(facts(os.getcwd()), indent=1, sort_keys=True))
