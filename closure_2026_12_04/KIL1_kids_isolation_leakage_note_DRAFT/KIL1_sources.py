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
HFG1 = "closure_2026_12_04/HFG1_host_free_g11a_own_errors/"
KSY1ADD = KSY1 + "ADDENDUM_2026-12-04_REVIEW.md"
CITE = "closure_2026_12_04/KIL1C_citation_lookup/CITATIONS.md"
REFCHK = "closure_2026_12_04/REFCHK1_second_reference_check/REFCHECK.md"
COUNT = KIT + "KIL1_count_overlap.json"
SOURCES = [KSI1 + f for f in ("ksi1.json", "RESULT.md", "DEPARTURES.md", "FROZEN_CRITERIA.md")] + \
          [KSY1 + f for f in ("ksy1.json", "ksy1.out", "ksy1_perbin.out", "ksy1_stage_recheck.json", "ksy1_t2_d6.json",
                              "RESULT.md", "DEPARTURES.md", "FROZEN_CRITERIA.md")] + \
          [KSI2 + f for f in ("ksi2.json", "RESULT.md", "FROZEN_CRITERIA.md")] + \
          [KSY1ADD] + [HFG1 + f for f in ("hfg1.json", "hfg1.out", "hfg1_info_model.json", "RESULT.md")] + \
          [ISO1, CRL1, TAE1, LTP1, FBL1REC, COUNT, CITE, REFCHK]
LANES = {"KSI1": KSI1, "KSY1": KSY1, "KSI2": KSI2, "HFG1": HFG1}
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
    # second reference check (PROVISIONAL web look-ups; D9)
    t = R(REFCHK)
    k1 = t[t.index("## Kit 1: KIL1"):t.index("## Kit 2: OORT1E")]
    m = _m(k1, r"fully matched on a second page \*\*(\d+)\*\* \(([0-9, ]+);")
    T["refchk.two_pages"] = ",".join(x.strip() for x in m.group(2).split(","))
    m = _m(k1, r"with a DIFFERS (\d+)\*\* \((\d+), title form\)")
    T["refchk.differs"] = m.group(2)
    m = _m(k1, r"not seen twice on a different page (\d+)\*\* \((\d+): the only page re-read; (\d+): the DOI field only\)")
    T["refchk.one_page"], T["refchk.doi_one_page"] = m.group(2), m.group(3)
    dif = t[t.index("## Every DIFFERS"):t.index("Differences in fields the kits do not print")]
    m = _m(dif, r'Kit prints: "(Photometric Redshift Calibration with Self Organising Maps)".*?Second pages: "(Photometric redshift calibration with self-organising maps)" \(DOI-fmt and CR')
    T["refchk.E4.title_arxiv"], T["refchk.E4.title_doi"] = m.group(1), m.group(2)
    T["refchk.E12.article"] = _one(k1, r"not printed by the kit; now seen on two pages: (\d+)\*\* \(IOP, DOI-fmt\)")
    T["refchk.E11.year"] = _one(k1, r"not printed \(IOP / DOI-fmt: (\d{4}); published")
    def quote_after(head):
        sub = t[t.index(head):]
        lines, started = [], False
        for ln in sub.splitlines()[1:]:
            if ln.startswith("> "): lines.append(ln[2:]); started = True
            elif started: break
        return " ".join(" ".join(lines).split())
    T["refchk.ack_desi"] = quote_after("### C1. DESI required acknowledgement")
    T["refchk.ack_kids"] = quote_after("### C2. KiDS required acknowledgement")
    c3 = t[t.index("### C3."):t.index("### C4.")]
    T["refchk.logm_group_unit"] = _one(c3, r"\| LOGMSTAR \| float64 \| \\\((\\log L_\\odot / h\^2)\\\) \|")
    T["refchk.logm_group_desc"] = _one(c3, r"\| float64 \| [^|]+\| (Stellar mass estimated from the) \[fastspecfit VAC\]")
    m = _m(c3, r"\| LOGMSTAR \| float32 \| (Msun) \| (Logarithmic stellar mass \(h=1\.0, Chabrier\+2003 initial mass function\)\.) \|")
    T["refchk.logm_fsf_unit"], T["refchk.logm_fsf_desc"] = m.group(1), m.group(2)
    c4 = t[t.index("### C4."):t.index("### C5.")]
    T["refchk.dr41_url"] = _one(c4, r"URL: (https://kids\.strw\.leidenuniv\.nl/DR4/index\.php)")
    T["refchk.dr41_date"] = _one(c4, r'dated "\((April 16 2020)\)"')
    V["refchk.dr41_tiles"] = float(_one(c4, r"of sources on (\d+) tiles has incorrect photometry flags"))
    t = R(KSI1 + "DEPARTURES.md")
    m = _m(t, r"At z = (" + NUM + r") it holds about (" + NUM + r") times the volume of B21's stated 3 Mpc sphere, and about (" + NUM + r") times W10's")
    V["ksi1.d10.z"], V["ksi1.d10.x_b21"], V["ksi1.d10.x_w10"] = (float(x) for x in m.groups())
    # KSY1 addendum
    t = R(KSY1ADD)
    m = _m(t, r"([0-9,]+) of its ([0-9,]+) lenses are not in f30, and ([0-9,]+) are not in f20")
    V["ksy1add.HF_not_f30"], V["ksy1add.n_HF"], V["ksy1add.HF_not_f20"] = (_int(x) for x in m.groups())
    m = _m(t, r"\| f20 \| ([0-9,]+) \| ([0-9,]+) \| ([0-9,]+) \| ([0-9,]+) \| ([0-9,]+) \|")
    for b, x in zip((1, 2, 3, 4, 0), m.groups()):
        V[f"ksy1add.f20.bin{b}" if b else "ksy1add.f20.all"] = _int(x)
    m = _m(t, r"The host-free drop is (" + NUM + r") / (" + NUM + r") sigma")
    V["ksy1add.drop_sig.canonical"], V["ksy1add.drop_sig.alt"] = float(m.group(1)), float(m.group(2))
    T["ksy1add.gap_why"] = _one(t, r"(each is weighted by its own randoms' inverse covariance)")
    # HFG1
    d = J(HFG1 + "hfg1.json")
    for ft in FT:
        wa = d["WA"][ft]["CENTRAL"]
        for grp in ("G100", "G200", "G300", "G1M", "G3M"):
            V[f"hfg1.{ft}.{grp}"], V[f"hfg1.{ft}.{grp}_sig"] = wa[grp]["logA"], wa[grp]["nsig"]
        V[f"hfg1.{ft}.chi2"], V[f"hfg1.{ft}.p"] = wa["chi2"], wa["p"]
        for st in ("HF345", "HF460"):
            x = d["WB"][ft][st]
            V[f"hfg1.{ft}.{st}.D"], V[f"hfg1.{ft}.{st}.D_sig"] = x["G1M"]["Delta"], x["G1M"]["sigma"]
            V[f"hfg1.{ft}.{st}.chi2"] = x["CENTRAL"]["chi2"]
            W[f"hfg1.{st}.own.{ft}"] = x["own_G11a_word"]; WS[f"hfg1.{st}.own.{ft}"] = HFG1 + "hfg1.out"
        W[f"hfg1.WB.{ft}"] = d["WB"][ft]["word"]; WS[f"hfg1.WB.{ft}"] = HFG1 + "hfg1.out"
        W[f"hfg1.word.{ft}"] = d["words"][ft]; WS[f"hfg1.word.{ft}"] = HFG1 + "hfg1.out"
        if d["recommendation"][ft] is not False:
            raise KeyError("HFG1 recommendation is not none")
    for st in ("W10", "HF230", "HF345", "HF460"):
        V[f"hfg1.n.{st}"] = float(d["checks"]["KA_sets"]["sizes"][st])
    d = J(HFG1 + "hfg1_info_model.json")
    for ft in FT:
        x = d["rows"][ft]
        V[f"hfg1.{ft}.split.D"], V[f"hfg1.{ft}.split.data"], V[f"hfg1.{ft}.split.model"] = x["Delta_G1M"], x["data_part"], x["model_part"]
        for k, kk in (("a1.G1M.W10", "a1_share_G1M|W10"), ("a1.G1M.HF", "a1_share_G1M|HF"),
                      ("a1.G3M.W10", "a1_share_G3M_additive|W10"), ("a1.G3M.HF", "a1_share_G3M_additive|HF")):
            V[f"hfg1.{ft}.{k}"] = x[kk]
    t = R(HFG1 + "RESULT.md")
    W["hfg1.recommendation"] = _one(t, r"\*\*(No recommendation)\.\*\*"); WS["hfg1.recommendation"] = HFG1 + "RESULT.md"
    V["hfg1.depth345"] = float(_one(t, r"HF345 \(dmin >= (\d+)\)")); V["hfg1.depth460"] = float(_one(t, r"HF460 \(dmin >= (\d+)\)"))
    V["hfg1.depth230"] = float(_one(t, r"host-free lenses \(dmin >= (\d+)\)"))
    m = _m(t, r"They hold (\d+) % and (\d+) % of HF230's lenses")
    V["hfg1.pct345"], V["hfg1.pct460"] = float(m.group(1)), float(m.group(2))
    # citations (PROVISIONAL look-ups): the quote and the entries
    t = R(CITE)
    T["cite.trust_quote"] = _one(t, r'Fig\. A\.3\): > "(When testing these models, we can only use the ESD profile of isolated KiDS-bright lenses within R<0\.3 h70.1 Mpc\.)"')
    T["cite.trust_where"] = _one(t, r"- (Appendix A), \"Isolated galaxy selection and validation\"")
    T["cite.accuracy_quote"] = _one(t, r'> "(our sample is accurate to .80%, in spite of it being flux-limited\.)"')
    T["cite.logmstar_unit"] = _one(t, r"units listed as (log Lsun/h\^2)")
    for m in re.finditer(r"### (E\d+)\. ([^\n]+)\n(.*?)(?=\n### |\n---)", raw[CITE].decode("utf-8"), re.S):
        eid, body = m.group(1), m.group(3)
        st = re.search(r"- Status: \*\*([A-Z ]+)\*\*", body)
        T[f"cite.{eid}.status"] = st.group(1) if st else "NONE"
        T[f"cite.{eid}.head"] = m.group(2).strip()
        for fld in ("Authors", "Title", "Journal", "DOI", "arXiv", "Official title on the page", "Version", "Name on the page",
                    "Made by", "Page read", "Group finder"):
            f_ = re.search(r"^- " + re.escape(fld) + r": (.+?)(?=\n- |\Z)", body, re.S | re.M)
            if f_:
                T[f"cite.{eid}.{fld.split()[0].lower()}"] = " ".join(f_.group(1).split())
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
    def touching(ref, rel):
        return [h[:10] for h in subprocess.run(["git", "-C", root, "log", ref, "--format=%h", "--", rel], capture_output=True, text=True).stdout.split()]
    for ref, suf in (("origin/main", ""), ("HEAD", "_local")):
        hs = touching(ref, KSI1 + "RESULT.md")          # newest first: second correction, first correction, result
        C["KSI1.corr2" + suf], C["KSI1.corr1" + suf] = hs[0], hs[-2]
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
