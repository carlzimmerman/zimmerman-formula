#!/usr/bin/env python3
"""WBD1 sources (DRAFT, NOT PUBLISHED): every number, lane word and short text the wide-binary distance note quotes,
read from the lanes' committed files at the pinned public commit PIN (FROZEN_CRITERIA.md section 1) with
`git show PIN:path`. Each blob read must equal the file's bytes on disk; otherwise this script stops.

Stdlib only. Run as `python3 -I -B WBD1_sources.py` (any cwd); prints a JSON dict with keys
  values  {fact_id: float}   numbers (json by key; md / out by regular expression)
  words   {fact_id: str}     lane words, exactly as the lanes print them
  wsrc    {fact_id: path}    the file in which each word must appear verbatim (audit A4)
  text    {fact_id: str}     short quoted strings (definitions, cut lists, reference fields, DOIs)
  ftag    {fact_id: str}     "canonical" / "alt" for footing-dependent facts, absent otherwise
  commits {fact_id: str}     lane commits on origin/main (git log origin/main)
  refs    [[id, status, [fields], label]]  references, only from PRIOR_ART.md
  sources {path: sha256}     every file read (its blob at PIN), repository-relative
  pin     str                PIN
`facts(root)` returns the same dict. No value is typed in. Bookkeeping only; interprets nothing; no new measurement.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, json, os, re, subprocess, sys

PIN = "12098d9b15"                         # origin/main as fetched in this checkout (DEPARTURES D2; was f0d7a2c8d1)
OLD_PIN = "f0d7a2c8d1"                     # every source that existed there must be byte-equal at PIN (D2)
C4 = "closure_2026_12_04/"
C3 = "closure_2026_12_03/"
FA1 = C4 + "DR4FA1_faintness_or_acceleration/"
FA2 = C4 + "DR4FA2_near_far_difference_replication/"
TD1 = C4 + "DR4TD1_distance_trend_and_companion_model/"
WBP = C4 + "DR4WBP1_wide_binary_distance_prior_art/PRIOR_ART.md"
PZ1C = C3 + "DR4PZ1_parallax_zero_point_propagation/FROZEN_CRITERIA.md"
SX1C = C3 + "DR4SX1_rb_outside_2_30_kau/FROZEN_CRITERIA.md"
XA1B = C3 + "DR4XA1_excess_anatomy_note/deposit/DR4XA1_note_body.tex"
XA1R = C3 + "DR4XA1_excess_anatomy_note/deposit/DR4XA1_record.json"
F1R = C3 + "DR4FIRST1_first_measurements_kit/DR4FIRST1_record.json"
KIL1M = C4 + "KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json"
KIL1B = C4 + "KIL1_kids_isolation_leakage_note_DRAFT/KIL1_note_body.tex"
TD2 = C4 + "DR4TD2_matched_distance_profile/"
RC = C4 + "WBD1C_reference_check/REFCHECK.md"
REV = C4 + "WBD1_wide_binary_distance_note_DRAFT/REVIEW_INDEPENDENT.md"
SOURCES = [FA1 + f for f in ("fa1_words.json", "fa1_words.out", "fa1_results.json", "RESULT.md", "DEPARTURES.md", "FROZEN_CRITERIA.md")] + \
          [FA2 + f for f in ("fa2_results.json", "fa2_results.out", "fa2_twins.out", "RESULT.md", "DEPARTURES.md", "FROZEN_CRITERIA.md")] + \
          [TD1 + f for f in ("td1_results.json", "td1_results.out", "td1_twins.json", "td1_twins.out", "td1_second.json",
                              "RESULT.md", "DEPARTURES.md", "FROZEN_CRITERIA.md")] + \
          [TD2 + f for f in ("td2_results.json", "td2_results.out", "td2_twins.json", "td2_twins.out", "RESULT.md", "DEPARTURES.md",
                              "FROZEN_CRITERIA.md")] + \
          [WBP, PZ1C, SX1C, XA1B, XA1R, F1R, KIL1M, KIL1B, RC, REV]
LANES = {"FA1": (FA1, "fa1_run.py", "fa1_power.out"), "FA2": (FA2, "fa2_run.py", "fa2_twins.out"),
         "TD1": (TD1, "td1_run.py", "td1_twins.out"), "TD2": (TD2, "td2_run.py", "td2_twins.out")}
FT = ("canonical", "alt")
TPL = {"TP6c": "canonical", "TP6a": "alt", "BLc": "canonical", "BLa": "alt"}
NUM = r"[+-]?\d+(?:\.\d+)?"
SLICES = ("0-100", "100-150", "150-200", "200-250", "250-300", "300-350", "350-400", "400-450", "450-500")
# references cited (PRIOR_ART.md entry id -> the status-table label that starts its row); order = numbering in the note
REFS = (("A1", "A1 Hernandez, Cookson, Cortés 2022"), ("A2", "A2 Hernandez 2023"), ("A4", "A4 Chae 2023"),
        ("A8", "A8 Chae et al. 2026"), ("A13", "A13 Banik et al. 2024"), ("A14", "A14 Cookson 2024"),
        ("A16", "A16 Cookson et al. 2026"), ("A15", "A15 Pittordis et al. 2025"), ("BBEL", "B Belokurov et al. 2020"),
        ("BSHE", "B Shepherd et al. 2026"), ("BELB", "B El-Badry review 2024"))
# reference numbering in the note: key -> REFCHECK.md ready-to-use block line (1-11 keep the first version's numbers)
REFS_RC = (("A1", 1), ("A2", 2), ("A4", 3), ("A8", 4), ("A13", 5), ("A14", 6), ("A16", 7), ("A15", 8), ("BBEL", 9),
           ("BSHE", 10), ("BELB", 11), ("GMIS", 12), ("GDR4", 13), ("EBRH", 15))
RC_LABEL = {12: "read on the ESA and arXiv pages; \u2020 field seen on one page", 13: "read on the arXiv and ESA pages; title form differs between pages",
            15: "read on one page; arXiv id from the first look-up"}
BHEAD = {"BBEL": "**Belokurov, Penoyre, Oh et al. 2020", "BSHE": "**Shepherd, Sutherland, Pittordis 2026",
         "BELB": "**El-Badry 2024 review"}


def git(root, *args):
    r = subprocess.run(["git", "-C", root] + list(args), capture_output=True)
    if r.returncode != 0:
        raise RuntimeError("git " + " ".join(args) + " failed")
    return r.stdout


def _flat(t):
    return " ".join(t.split())


def _m(text, pat):
    m = re.search(pat, _flat(text))
    if not m:
        raise KeyError(f"pattern not found: {pat!r}")
    return m


def _one(text, pat, g=1):
    return _m(text, pat).group(g)


def _num(s):
    return float(s.replace(",", "").replace("−", "-"))


def ref_entry(wbp, eid):
    """The PRIOR_ART.md line(s) of one entry: a table-A row, or a section-B bold paragraph."""
    if eid.startswith("A"):
        m = re.search(r"^\| " + eid + r" \| ([^|]+) \|", wbp, re.M)
        return m.group(1).strip()
    head = BHEAD[eid]
    i = wbp.index(head)
    j = wbp.index("\n- ", i) if "\n- " in wbp[i:] else len(wbp)
    return _flat(wbp[i:j])


def ref_fields(entry, eid):
    """Fields the look-up saw, cut from the entry's own text (each must appear verbatim in it)."""
    e = entry.lstrip("*")
    m = re.match(r"(.+?) (\d{4})\b", e)
    authors, year = m.group(1), m.group(2)
    rest = e[m.end():]
    jm = re.match(r",\s*([A-Za-z][^(,]*?(?:,\s*\d+)?(?:,\s*[A-Za-z0-9]+)?)\s*(?:\(doi|,\s*arXiv|\(abs|$)", rest)
    journal = jm.group(1).strip() if jm else None
    if journal and (journal.startswith("arXiv") or journal.startswith("review")):
        journal = None
    if eid == "BELB":
        journal = None
    doi = re.search(r"doi (10\.[^ )]+)", e)
    arx = re.search(r"arXiv (\d{4}\.\d{4,5})", e)
    return [authors, year] + ([journal] if journal else []) + (["doi:" + doi.group(1)] if doi else []) + (["arXiv:" + arx.group(1)] if arx else [])


def facts(root):
    raw, disk_bad = {}, []
    def R(rel):
        if rel not in raw:
            b = git(root, "show", f"{PIN}:{rel}")
            d = open(os.path.join(root, rel), "rb").read() if os.path.isfile(os.path.join(root, rel)) else None
            if d != b:
                disk_bad.append(rel)
            raw[rel] = b
        return raw[rel].decode("utf-8")
    J = lambda rel: json.loads(R(rel).replace("NaN", "null"))
    V, W, WS, T, FTG, C = {}, {}, {}, {}, {}, {}

    # ------------------------------------------------------------------ DR4FA1
    d = J(FA1 + "fa1_words.json")
    for smp in ("U", "V"):
        for ft in FT:
            W[f"fa1.{smp}.{ft}"] = d[smp][ft]["word"]; WS[f"fa1.{smp}.{ft}"] = FA1 + "fa1_words.out"; FTG[f"fa1.{smp}.{ft}"] = ft
            V[f"fa1.{smp}.{ft}.powerG"] = d[smp][ft]["power_G"]; FTG[f"fa1.{smp}.{ft}.powerG"] = ft
    for ft in FT:
        W[f"fa1.UV.{ft}"] = d["UV"][ft]["word"]; WS[f"fa1.UV.{ft}"] = FA1 + "fa1_words.out"; FTG[f"fa1.UV.{ft}"] = ft
    V["fa1.duv"], V["fa1.duv_sig"], V["fa1.duv_power"], V["fa1.duv_faint"] = (d["UV"]["canonical"][k] for k in ("D", "sig", "power", "bUV"))
    d = J(FA1 + "fa1_results.json")
    for smp in ("U", "V"):
        for row in ("AmA", "G_m", "S_m"):
            V[f"fa1.{smp}.{row}"], V[f"fa1.{smp}.{row}_sig"] = d["rows"][smp][row]["val"], d["rows"][smp][row]["sig"]
    t = R(FA1 + "RESULT.md")
    V["fa1.tp6_duv"] = _num(_one(t, r"predicts no difference \(TP6 plant: (" + NUM + r")\)"))
    m = _m(t, r"about the size the record-size law gives \((" + NUM + r") / (" + NUM + r")\)")
    V["fa1.tp6_Gm.canonical"], V["fa1.tp6_Gm.alt"] = _num(m.group(1)), _num(m.group(2))
    FTG["fa1.tp6_Gm.canonical"], FTG["fa1.tp6_Gm.alt"] = "canonical", "alt"

    # ------------------------------------------------------------------ DR4FA2
    d = J(FA2 + "fa2_results.json")
    q1 = d["Q1"]
    V["fa2.D1"], V["fa2.s1"], V["fa2.z1"], V["fa2.ncell"] = q1["D1"], q1["s1"], q1["z"], float(q1["ncell"])
    W["fa2.Q1"] = q1["word"]; WS["fa2.Q1"] = FA2 + "RESULT.md"
    for k in ("fa1_cell_convention", "g_only", "Mabs_only", "unmatched", "fine_10x8"):
        V[f"fa2.info.{k}"], V[f"fa2.info.{k}_sig"] = q1["info"][k]["val"], q1["info"][k]["sig"]
    for k in ("E1a", "E1b", "E2a", "E2b", "E3", "E4", "E5", "E6", "E7"):
        V[f"fa2.{k}"], V[f"fa2.{k}_sig"] = d["Q2"][k]["val"], d["Q2"][k]["sig"]
    for k in ("E1a", "E5", "E7"):
        V[f"fa2.{k}.keptU"], V[f"fa2.{k}.keptV"] = float(d["Q2"][k]["kept"]["U"]), float(d["Q2"][k]["kept"]["V"])
    for k in ("Z1", "Z2", "Z3", "Z4", "Z5", "Z6", "Z7", "ZS"):
        V[f"fa2.{k}"], V[f"fa2.{k}_sig"] = d["Q3"]["configs"][k]["val"], d["Q3"]["configs"][k]["sig"]
    V["fa2.ZS.shift"] = _num(_one(d["Q3"]["configs"]["ZS"]["label"], r"stress (" + NUM + r") \(info\)"))
    V["fa2.cross"], V["fa2.cross_sig"] = d["Q3"]["crossing"]["delta0"], d["Q3"]["crossing"]["sigma"]
    V["fa2.Dabs"], V["fa2.Dabs_sig"] = d["Q4"]["Dabs"]["val"], d["Q4"]["Dabs"]["sig"]
    V["fa2.Dapp"], V["fa2.Dapp_sig"] = d["Q4"]["Dapp"]["val"], d["Q4"]["Dapp"]["sig"]
    V["fa2.q4.fracU"], V["fa2.q4.fracV"] = d["Q4"]["frac"]["U"], d["Q4"]["frac"]["V"]
    for k in ("d01", "d12", "d23", "d03"):
        V[f"fa2.{k}"], V[f"fa2.{k}_sig"] = d["Q5"]["eval"][k][0], d["Q5"]["eval"][k][1]
    V["fa2.C"], V["fa2.C_sig"] = d["Q5"]["eval"]["C"][0], d["Q5"]["eval"]["C"][1]
    W["fa2.Q5"] = d["words"]["Q5"]; WS["fa2.Q5"] = FA2 + "RESULT.md"
    W["fa2.overall"] = d["words"]["overall"]; WS["fa2.overall"] = FA2 + "RESULT.md"
    for j, (val, sig) in enumerate(d["Q5"]["levels9"]):
        V[f"fa2.lev9.{j}"], V[f"fa2.lev9.{j}_sig"] = val, sig
    for j, row in enumerate(d["Q5"]["levels"]):
        V[f"fa2.lev4.{j}"], V[f"fa2.lev4.{j}_sig"] = row[0], row[1]
    t = R(FA2 + "DEPARTURES.md")
    m = _m(t, r"SD of z is (" + NUM + r") \(d01\), (" + NUM + r") \(d12\), (" + NUM + r") \(d23\), \*\*(" + NUM + r") \(d03\)\*\* and (" + NUM + r") \(C\)")
    for k, g in zip(("d01", "d12", "d23", "d03", "C"), m.groups()):
        V[f"fa2.widen.{k}"] = _num(g)
    t = R(FA2 + "RESULT.md")
    m = _m(t, r"\| T-TP6 canonical / alt: .*? \| e (" + NUM + r") / (" + NUM + r"); 10/10")
    V["fa2.eTP6.canonical"], V["fa2.eTP6.alt"] = _num(m.group(1)), _num(m.group(2))
    FTG["fa2.eTP6.canonical"], FTG["fa2.eTP6.alt"] = "canonical", "alt"
    m = _m(t, r"V is above U in (\d+) of (\d+) cells")
    V["fa2.cells_above"], V["fa2.cells_all"] = float(m.group(1)), float(m.group(2))
    m = _m(t, r"\| T-Q5: Newton NOT SEPARATED >= 9; V x 1\.073 STEP >= 8; linear trend not STEP >= 8 \| (\d+) / (\d+) / (\d+) ")
    V["fa2.tq5.newton"], V["fa2.tq5.step"], V["fa2.tq5.trend"] = (float(x) for x in m.groups())
    m = _m(t, r"\| T-APP \(beta (" + NUM + r"), sized to make the data's D_UV\): reads apparent faintness >= 8/10 \| (\d+)/10")
    V["fa2.tapp.beta"], V["fa2.tapp.n"] = _num(m.group(1)), float(m.group(2))
    t = R(FA2 + "FROZEN_CRITERIA.md")
    m = _m(t, r"sample U \(< 250 pc, ([0-9,]+) pairs; wide pool ([0-9,]+)\) and sample V \(250-500 pc, ([0-9,]+) pairs; wide pool ([0-9,]+)\)")
    V["n.U"], V["n.wideU"], V["n.V"], V["n.wideV"] = (_num(x) for x in m.groups())
    V["pz.c1"] = _num(_one(t, r"offset c1 = (" + NUM + r") \+- " + NUM + r" microarcsec"))
    V["pz.range_lo"], V["pz.range_hi"] = (_num(x) for x in _m(t, r"allowed range \[(" + NUM + r"), (" + NUM + r")\] mas").groups())
    m = _m(t, r"truncation T_i < 3 for (" + NUM + r") % of U, (" + NUM + r") % of V")
    V["fa2.trunc.U"], V["fa2.trunc.V"] = _num(m.group(1)), _num(m.group(2))
    T["fa2.cuts"] = _one(t, r"\| P10 \| (magnitude limit G < 17 both stars, RUWE < 1\.4, ipd <= 2, A_V < 0\.5, mass 0\.464-4\.31, RV screen, cut 12 and cut 15 NOT applied) \|")
    T["fa2.P4"] = _one(t, r"\| P4 \| R_chance: builder's stage F on the 250 pc extract \| shell stage F \(DR4SF1 needed-pairs route, gated equal maths\) on the shell extract \| (the field densities are each extract's own; cannot be recomputed here)")
    m = _m(t, r"\| P5 \| (cut 13) \(triple search, extract fallback\) neighbour window \| (\[0, 250\) pc) \| (\[250, 500\) pc) \|")
    T["fa2.P5.cut"], T["fa2.P5.U"], T["fa2.P5.V"] = m.groups()
    V["fa2.nsky"] = float(_one(t, r"Mocks: (\d+) conditioned Newton skies per sample"))
    V["fa2.ncut_min"] = float(_one(t, r"cells with n >= (\d+) in both\s*samples"))

    # ------------------------------------------------------------------ DR4TD1
    d = J(TD1 + "td1_results.json")
    full = d["Q1"]["C"]["word"]
    W["td1.q1.word"], W["td1.q1.rule"] = full.split("; the rule alone gives ")
    WS["td1.q1.word"] = WS["td1.q1.rule"] = TD1 + "td1_results.out"
    for pop in ("C", "HI", "LO", "F_hi"):
        q = d["Q1"][pop]
        V[f"td1.{pop}.Dm"], V[f"td1.{pop}.sem"], V[f"td1.{pop}.f"], V[f"td1.{pop}.sf"], V[f"td1.{pop}.z"] = q["Dm"], q["sem"], q["f"], q["sf"], q["z"]
    W["td1.Fhi.word"] = d["Q1"]["F_hi"]["word"]; WS["td1.Fhi.word"] = TD1 + "td1_results.out"
    for ab in ("NV", "NR", "DF"):
        V[f"td1.{ab}.Dm"] = d["Q1"][ab]["Dm"]
    V["td1.sp.main"], V["td1.sp.second"] = d["second_path"]["main"], d["second_path"]["second"]
    V["td1.sp.sem"] = J(TD1 + "td1_second.json")["DUV_sem"]
    V["td1.data.duv"], V["td1.data.duv_sig"] = d["data"]["DUV"][0], d["data"]["DUV"][1]
    for pool in ("wide", "close", "rise"):
        for j in range(9):
            V[f"td1.data.{pool}.{j}"], V[f"td1.data.{pool}.{j}_sig"] = d["data"]["lev"][pool][j], d["data"]["sig"][pool][j]
            q = d["Q2"][pool]["C"]
            V[f"td1.mod.{pool}.{j}"], V[f"td1.mod.{pool}.{j}_sem"] = q["model"][j], q["model_sem"][j]
            V[f"td1.res.{pool}.{j}"], V[f"td1.res.{pool}.{j}_sig"] = q["resid"][j], q["sig"][j]
        V[f"td1.res.{pool}.all"], V[f"td1.res.{pool}.all_sig"] = d["Q2"][pool]["C"]["overall"]
    V["td1.res.duv"], V["td1.res.duv_sig"] = d["Q2"]["DUV"]["C"]["resid"], d["Q2"]["DUV"]["C"]["sig"]
    V["td1.slope.data"], V["td1.slope.data_sig"] = d["data"]["limits"]["wide"]["B"]
    V["td1.slope.C"], V["td1.slope.C_f"] = d["Q1B"]["C"]["Bm"], d["Q1B"]["C"]["f"]
    for st in ("wide", "close", "rise"):
        for form in ("L1", "L2", "D", "D2"):
            q = d["Q3"][st][form]
            k = f"td1.q3.{st}.{form}"
            V[k + ".l"], V[k + ".s"], V[k + ".seff"], V[k + ".zN"], V[k + ".zC"] = q["l"], q["s"], q["sig_eff"], q["zN"], q["zC"]
            for fam, (mu, sem) in q["mu"].items():
                V[k + f".mu.{fam}"], V[k + f".mu.{fam}_sem"] = mu, sem
                if fam in TPL: FTG[k + f".mu.{fam}"] = FTG[k + f".mu.{fam}_sem"] = TPL[fam]
            for tp, x in q["words"].items():
                W[k + f".w.{tp}"] = x["word"]; WS[k + f".w.{tp}"] = TD1 + "td1_results.out"; FTG[k + f".w.{tp}"] = TPL[tp]
                V[k + f".sep.{tp}"], V[k + f".zT.{tp}"] = x["sep"], x["zT"]; FTG[k + f".sep.{tp}"] = FTG[k + f".zT.{tp}"] = TPL[tp]
    d = J(TD1 + "td1_twins.json")
    for tp in TPL:
        p = d["POW"][tp]["wide"]["L1"]
        V[f"td1.pow.{tp}.sep"], V[f"td1.pow.{tp}.PAT"], V[f"td1.pow.{tp}.FAC"], V[f"td1.pow.{tp}.FAN"] = p["sep"], p["P_AT"], p["P_FA_C"], p["P_FA_N"]
        for k_ in ("sep", "PAT", "FAC", "FAN"): FTG[f"td1.pow.{tp}.{k_}"] = TPL[tp]
    for tp in ("BLc", "BLa"):
        V[f"td1.twt.{tp}"] = float(d["TWT"][tp]["n_at"]); FTG[f"td1.twt.{tp}"] = TPL[tp]
    for j in range(9):
        V[f"td1.x.{j}"] = d["X"]["wide"][j]
        g = d["DIAG"][j]["wide"]
        for k_ in ("pair", "f7", "f8", "f13", "res", "vadd"):
            V[f"td1.diag.{j}.{k_}"] = g[k_]
    t = R(TD1 + "FROZEN_CRITERIA.md")
    m = _m(t, r"\*\*PASS\*\* if \|D2 - D1\| <= (" + NUM + r") \+ (" + NUM + r") \|D1\|")
    V["td1.tol.a"], V["td1.tol.b"] = _num(m.group(1)), _num(m.group(2))
    V["td1.nsky.C"] = float(_one(t, r"\| C central \(0\) \| (\d+): k 0-31"))
    t = R(TD1 + "RESULT.md")
    T["td1.detector"] = _one(t, r"\(DR4CS1's H4, PROVISIONAL\): (the resolution limit 1\.2 arcsec, the ipd window 0\.15-1\.2 arcsec with Delta G < 4, the resolved-triple screen G2 < 20, a Gaussian single-star RUWE by G, sigma_eff by G), all calibrated")
    T["td1.population"] = _one(t, r"PROVISIONAL and from memory \((fraction 0\.27-0\.46 by mass; log P 5\.03 \+- 2\.28; flat q above 0\.1; e uniform below 0\.9; stability a < s / 3)\)")
    T["td1.fscale"] = _one(t, r"the fraction scale dominates \((D_UV 0\.019-0\.051 across 0\.75-1\.5)\)")
    V["td1.close_sep_max"] = _num(_one(t, r"The close pool cannot see either template \(sep below (" + NUM + r")\)"))
    t = R(TD1 + "DEPARTURES.md")
    T["td1.d01.5"] = _one(t, r"5\. \*\*Power table\.\*\* (sep in the power table uses sigma_eff = max\(the median own fit sigma of the C calibration skies, SD_C\); each sky's word uses its own fit sigma, as frozen)")

    # ------------------------------------------------------------------ DR4TD1, more (populations, slopes, sky counts)
    d = J(TD1 + "td1_results.json")
    for pop in ("C", "HI", "LO", "F_hi", "F_lo"):
        V[f"td1.R.{pop}"] = float(d["MOD"][pop]["R"])
        for j in range(9):
            V[f"td1.pop.{pop}.wide.{j}"], V[f"td1.pop.{pop}.wide.{j}_sem"] = d["MOD"][pop]["lev"]["wide"][0][j], d["MOD"][pop]["lev"]["wide"][1][j]
        V[f"td1.pop.{pop}.Bclose"] = d["MOD"][pop]["B"]["close"][0]
        V[f"td1.pop.{pop}.limL1"] = d["MOD"][pop]["lim"]["wide"]["L1"][0]
    for pop in ("C", "HI", "LO"):
        V[f"td1.pop.{pop}.wres"], V[f"td1.pop.{pop}.wres_sig"] = d["Q2"]["wide"][pop]["overall"]
        V[f"td1.pop.{pop}.cres"], V[f"td1.pop.{pop}.cres_sig"] = d["Q2"]["close"][pop]["overall"]
    V["td1.Bclose.data"], V["td1.Bclose.data_sig"] = d["data"]["limits"]["close"]["B"]
    V["td1.Brise.data"], V["td1.Brise.data_sig"] = d["data"]["limits"]["rise"]["B"]
    t = R(TD1 + "FROZEN_CRITERIA.md")
    m = _m(t, r"U 0-100 ([0-9,]+) / ([0-9,]+); .*?450-500 ([0-9,]+) / ([0-9,]+)\.")
    V["td1.nwide.0"], V["td1.nclose.0"], V["td1.nwide.8"], V["td1.nclose.8"] = (_num(x) for x in m.groups())

    # ------------------------------------------------------------------ DR4TD2 (matched profile on one common cell mix)
    d = J(TD2 + "td2_results.json")
    for k, path in (("q1", ("Q1",)), ("q3", ("Q3",)), ("q4", ("Q4",)), ("q5c", ("Q5_close",)), ("q5r", ("Q5_rise",))):
        W[f"td2.{k}"] = d["words"][path[0]]; WS[f"td2.{k}"] = TD2 + "td2_results.out"
    for tp in ("TP6c", "TP6a", "BLc", "BLa"):
        for fm in ("L1", "L2", "D"):
            W[f"td2.q2.{tp}.{fm}"] = d["words"]["Q2"][tp][fm]; WS[f"td2.q2.{tp}.{fm}"] = TD2 + "td2_results.out"; FTG[f"td2.q2.{tp}.{fm}"] = TPL[tp]
    pm = d["Q1"]["P_main"]
    V["td2.lo"], V["td2.hi"], V["td2.ncell"] = float(pm["range"][0]), float(pm["range"][1]), float(pm["ncell"])
    for j in range(8):
        for k in ("pool", "kept", "frac", "mf", "x", "l", "s"):
            V[f"td2.{k}.{j}"] = float(pm[k][j])
    V["td2.B"], V["td2.B_sig"] = pm["B"]; V["td2.e2e"], V["td2.e2e_sig"] = pm["e2e"]
    for g in ("A_main", "M_main", "P_near"):
        V[f"td2.{g}.B"], V[f"td2.{g}.B_sig"] = d["Q1"][g]["B"]; V[f"td2.{g}.lo"] = float(d["Q1"][g]["range"][0]); V[f"td2.{g}.hi"] = float(d["Q1"][g]["range"][1])
        W[f"td2.{g}.word"] = d["Q1"][g]["word"]; WS[f"td2.{g}.word"] = TD2 + "td2_results.out"
    V["td2.near.l0"], V["td2.near.l0_sig"], V["td2.near.mf0"] = d["Q1"]["P_near"]["l"][0], d["Q1"]["P_near"]["s"][0], d["Q1"]["P_near"]["mf"][0]
    V["td2.own.B"], V["td2.own.B_sig"] = d["own"]["B"]; V["td2.own.L1"], V["td2.own.L1_sig"] = d["own"]["L1"]
    for j in range(9):
        V[f"td2.own.l.{j}"] = d["own"]["l"][j]
    q = d["Q3"]
    V["td2.S"], V["td2.S_sig"], V["td2.Slo"], V["td2.Shi"], V["td2.Sflo"], V["td2.Sfhi"] = q["S"], q["sS"], q["bound"][0], q["bound"][1], q["bound_frac"][0], q["bound_frac"][1]
    V["td2.Spow"], V["td2.Spowfull"] = q["power"], q["power_full"]
    q = d["Q4"]
    for j in range(6):
        V[f"td2.q4.{j}"], V[f"td2.q4.{j}_sig"] = q["bins"][j][0], q["bins"][j][1]
    V["td2.q4.low"], V["td2.q4.low_sig"] = q["low"][0], q["low"][1]; V["td2.q4.high"], V["td2.q4.high_sig"] = q["high"][0], q["high"][1]
    V["td2.q4.LH"], V["td2.q4.LH_sig"] = q["LH"]; V["td2.q4.chi2"], V["td2.q4.dof"], V["td2.q4.p"] = q["info"]["chi2"], float(q["info"]["dof"]), q["info"]["p"]
    L1 = d["Q2"]["P_main"]["L1"]
    V["td2.L1"], V["td2.L1_sig"] = L1["l"], L1["s"]
    for fam, (mu, sem) in L1["mu"].items():
        V[f"td2.mu.{fam}"] = mu
        if fam.split("_")[0] in TPL: FTG[f"td2.mu.{fam}"] = TPL[fam.split("_")[0]]
    x = L1["words"]["BLa"]["per"]["LO"]
    V["td2.BLa.LO.sep"], V["td2.BLa.LO.zT"] = x["sep"], x["zT"]; FTG["td2.BLa.LO.sep"] = FTG["td2.BLa.LO.zT"] = "alt"
    W["td2.BLa.LO.word"] = x["word"]; WS["td2.BLa.LO.word"] = TD2 + "td2_results.out"; FTG["td2.BLa.LO.word"] = "alt"
    for pop in ("N", "C", "HI", "LO"):
        V[f"td2.zP.{pop}"] = L1["words"]["TP6c"]["per"][pop]["zC"]
        for tp in ("TP6c", "TP6a", "BLc", "BLa"):
            V[f"td2.sep.{tp}.{pop}"] = L1["words"][tp]["per"][pop]["sep"]; FTG[f"td2.sep.{tp}.{pop}"] = TPL[tp]
    W["td2.near.D.BLa"] = d["Q2"]["P_near"]["D"]["words"]["BLa"]["combined"]; WS["td2.near.D.BLa"] = TD2 + "td2_results.out"; FTG["td2.near.D.BLa"] = "alt"
    c3 = d["Q5"]["C3"]
    V["td2.c3.B"], V["td2.c3.B_sig"] = c3["B"], c3["se"]; V["td2.c3.rB"], V["td2.c3.rB_sig"] = c3["rise"]["B"], c3["rise"]["se"]
    V["td2.c2.B"], V["td2.c2.B_sig"] = d["Q5"]["C2"]["B"], d["Q5"]["C2"]["se"]
    W["td2.c2.word"] = d["Q5"]["C2"]["word"]; WS["td2.c2.word"] = TD2 + "td2_results.out"
    d = J(TD2 + "td2_twins.json")
    for k in ("none", "tp6c", "tp6a", "boost", "trend", "low", "mix"):
        for j in range(6):
            V[f"td2.pred.{k}.{j}"] = d["twins"][k]["q4_bins"][j]
    for pop in ("C", "HI", "LO"):
        for j in range(6):
            V[f"td2.pred.{pop}.{j}"] = d["companions"][pop]["q4_bins"][j]
        V[f"td2.compB.{pop}"] = d["companions"][pop]["P_main_B"]
    V["td2.mixB"] = d["twins"]["mix"]["P_main"]["B"]
    V["td2.pow.same"], V["td2.pow.low"] = d["pow"]["q4_same"], d["pow"]["q4_low"]
    V["td2.R.C"], V["td2.R.N"] = float(d["CAL"]["P_main"]["C"]["L1"]["R"]), float(d["CAL"]["P_main"]["N"]["L1"]["R"])
    for pop in ("C", "HI", "LO"):
        V[f"td2.prof.{pop}.0"], V[f"td2.prof.{pop}.7"] = d["model_profiles"][pop]["P_main"][0], d["model_profiles"][pop]["P_main"][7]
    t = R(TD2 + "DEPARTURES.md")
    V["td2.mix_own"] = _num(_one(t, r"mean own-mix slope (" + NUM + r") per 100 pc"))
    t = R(TD2 + "FROZEN_CRITERIA.md")
    T["td2.mfslices"] = _one(t, r"Fainter-star median mass per slice (0\.32, [0-9., ]+ Msun) \(wide\)")
    T["td2.theta3"] = _one(t, r"close share below 3 / 4 arcsec per slice (0\.00 / 0\.04 \(0-100\) rising to 0\.55 / 0\.92 \(450-500\))")

    # ------------------------------------------------------------------ the independent review's recomputations (labelled as such, never an analysis number)
    t = R(REV)
    T["rev.vceil"] = _one(t, r"the median noiseless ceiling in vtilde falls from (2\.18) \(0-100 pc\) to (?:1\.68)")
    T["rev.vceil2"] = _one(t, r"the median noiseless ceiling in vtilde falls from 2\.18 \(0-100 pc\) to (1\.68) \(450-500 pc\)")
    T["rev.rchance"] = _one(t, r"chance pairs are at most (0\.1 %) per slice")
    T["rev.ipd"] = _one(t, r"Define \"ipd <= 2\" as (ipd_frac_multi_peak <= 2 \(%\))")
    # DR4SX1's description of the host cuts the mocks share with the data
    t = R(SX1C)
    T["sx1.orbit"] = _one(t, r"\((parallax consistency within 6 sigma below 4 arcsec, 3 sigma above); (dmu < dmu_orb\(5 Msun\) \+ 2 sigma_dmu with the brighter star's parallax)\)", 2)
    T["sx1.plx"] = _one(t, r"\((parallax consistency within 6 sigma below 4 arcsec, 3 sigma above); dmu < dmu_orb")
    t = R(FA2 + "FROZEN_CRITERIA.md")
    T["fa2.bmin"] = _one(t, r"superseded by the later cuts \(\\\|b\\\| > (\d+), S/N >= 40\)")
    T["fa2.P1cuts"] = _one(t, r"superseded by the later cuts \(\\\|b\\\| > 15, (S/N >= 40)\)")

    # ------------------------------------------------------------------ context
    t = R(PZ1C)
    T["ctx.vtilde"] = _one(t, r"(vtilde = v_perp / sqrt\(G M_t / sep\))")
    T["ctx.vperp"] = _one(t, r"(v_perp = 4\.74047 x \|Delta mu\| x dist/1000)")
    T["ctx.skies"] = _one(t, r"\((orbit pool, noise Cholesky, perspective, rejection on the cuts that act on noise or velocity)\)")
    t = R(SX1C)
    T["ctx.H2"] = _one(t, r"\*\*H2_f\*\*: (the bare law) \(Arm A\)")
    T["ctx.H2def"] = _one(t, r"\*\*H2_f\*\*: the bare law \(Arm A\), (sqrt of ARA5's mu-averaged force boost B_M1 at the true 3-D separation)")
    t = R(TD1 + "FROZEN_CRITERIA.md")
    m = _m(t, r"ginf (" + NUM + r") \(canonical, a0 (" + NUM + r"e-\d+)\) / (" + NUM + r") \(alt, a0 (" + NUM + r"e-\d+)\)")
    V["tp6.ginf.canonical"], V["a0.canonical"], V["tp6.ginf.alt"], V["a0.alt"] = (_num(x) for x in m.groups())
    for k_ in ("tp6.ginf", "a0"):
        FTG[k_ + ".canonical"], FTG[k_ + ".alt"] = "canonical", "alt"
    t = R(FA1 + "RESULT.md")
    T["ctx.tp6shape"] = _one(t, r"TP6's shape (1 \+ \(ginf - 1\) yE / \(yE \+ y\))")
    t = R(XA1B)
    T["ctx.xa1"] = _one(t, r"It does not: (at the same \$\\theta\$ the 250--500 pc sample has about twice the excess of the \$<\$250 pc sample in every bin)")
    T["doi.xa1"] = json.loads(R(XA1R))["doi"]
    T["doi.first1"] = json.loads(R(F1R))["doi"]
    km = json.loads(R(KIL1M))["metadata"]
    T["kil1.creators"] = json.dumps(km["creators"], ensure_ascii=False, sort_keys=True)
    T["kil1.license"] = km["license"]
    T["kil1.author_tex"] = _one(R(KIL1B), r"(\\author\{Carl P\.\\ Zimmerman\\\\ \\small Briar Creek Tech\})")

    # ------------------------------------------------------------------ references: PRIOR_ART.md (first look-up) + REFCHECK.md (second check)
    wbp = R(WBP)
    rc = R(RC)
    for eid, label in REFS:                                  # first look-up statuses, kept as facts
        row = re.search(r"^\| " + re.escape(label) + r" \| ([A-Z ()a-zHTML]+?) \|", wbp, re.M)
        T[f"wbp.{eid}.status"] = row.group(1).strip()
    blk = rc[rc.index("## Ready-to-use reference block"):rc.index("Acknowledgement: the text quoted in section C")]
    lines = dict(re.findall(r"^(\d+)\. (.+)$", blk, re.M))
    cnt = _flat(rc[rc.index("**Count:**"):rc.index("## Every DIFFERS")])
    grp = {}
    for n_ in re.search(r"fully matched on a second page \*\*\d+\*\* \(([\d, ]+)\)", cnt).group(1).split(","): grp[int(n_)] = "read on two pages"
    grp[int(re.search(r"with a DIFFERS \d+\*\* \((\d+):", cnt).group(1))] = "read on two pages; author order differs between them, the publisher's printed"
    for n_ in re.search(r"\((\d+), (\d+), (\d+): every bibliographic field matches", cnt).groups(): grp[int(n_)] = "read on two pages; arXiv id on arXiv pages only"
    for n_ in re.search(r"; (\d+), (\d+): arXiv only", cnt).groups(): grp[int(n_)] = "read on arXiv pages only"
    grp[int(re.search(r"; (\d+): article number", cnt).group(1))] = "read on two pages except the article number"
    grp[int(re.search(r"; (\d+): arXiv id on arXiv only, and a journal version", cnt).group(1))] = "journal fields on one page (Crossref); arXiv id on arXiv pages only"
    dtab = rc[rc.index("## D. References a referee would expect"):rc.index("## Ready-to-use reference block")]
    def drow(tag):
        m_ = re.search(r"^\| " + tag + r" \| [^|]+\| ([^|]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \|$", dtab, re.M)
        return [x.strip() for x in m_.groups()]
    ctab = {m_.group(1): m_.group(2).strip() for m_ in re.finditer(r"^\| ([AC]\d+) \| ([^|]+) \|", wbp, re.M)}
    refs = []
    for key, n_ in REFS_RC:
        refs.append([key, "REFCHECK block " + str(n_), lines[str(n_)].rstrip("."), grp.get(n_) or RC_LABEL[n_]])
    for key, tag in (("SAG", "D4a"), ("PAS", "D4b")):
        f_, what, pages, st = drow(tag)
        refs.append([key, "REFCHECK section D " + tag + " (" + st + ")", f_, "read on one page"])
        T[f"rc.{key}.what"] = what
    for key, tag in (("RAG", "C1"), ("MOE", "C9"), ("PS23", "A12"), ("CH24", "A6")):
        refs.append([key, "PRIOR_ART.md " + tag, ctab[tag], "read on one page in the first look-up; title not recorded"])
    T["rc.EBRH.what"] = drow("D1")[1]
    T["rc.ack"] = rc[rc.index("**Acknowledgement text**"):].split("\n> ", 1)[1].split("\n")[0].strip()
    T["rc.ack_tex"] = rc[rc.index("LaTeX version as given on the same page:"):].split("```\n", 1)[1].split("```")[0].rstrip("\n")
    T["rc.ack_url"] = _one(rc, r"URL: (https://gea\.esac\.esa\.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/)")
    T["rc.cite_ask"] = _one(rc, r"\*\*How to cite Gaia DR4\*\* \(same page, exact\): \"(If you have used Gaia DR4 data in your research, please cite both the Gaia mission paper and the Gaia DR4 release paper:)\"")
    T["rc.hern.cut"] = _one(rc, r"Cut: \"(for a distance cut of D < 125 pc leaves only 1352 binary pairs\.)\"")
    T["rc.banik.ar5iv"] = _one(rc, r"ar5iv \(2311\.03436\): \"(Indranil Banik, Will Sutherland, Charalambos Pittordis, Benoit Famaey, Rodrigo Ibata, Steffen Mieske, Hongsheng Zhao)\"")
    T["rc.pas.wbp"] = _one(wbp, r"\| A18 \|[^|]+\|[^|]+\|[^|]+\|[^|]+\| (14 removed \(12 for RV variability\); 9 of 12 fit bound orbits, 3 do not) \|")
    T["rc.ps23"] = _one(wbp, r"\| A12 \|[^|]+\| EDR3 \| (73,159 candidates, d < 300 pc, G < 17) \|")
    T["rc.ch24"] = _one(wbp, r"\| A6 \|[^|]+\|[^|]+\|[^|]+\|[^|]+\| (Gamma = 0\.068 \+- 0\.015 \(stat\) -0\.015/\+0\.024 \(syst\) for s/r_M ≳ 0\.7)")
    T["rc.moe"] = _one(wbp, r"companions \(q > 0\.1, log P < 8\) per primary: (0\.50 \+- 0\.04) \(solar-type\)")
    T["rc.rag"] = _one(wbp, r"\| (single 56 % \+- 2 %, double 33 % \+- 2 %, triple 8 % \+- 1 %, higher 3 % \+- 1 %) \|")
    # statements the note makes about the papers (text fragments as PRIOR_ART.md records them)
    T["wbp.chae.m80"] = _one(wbp, r"within 80 pc \(clean\) f_multi = (" + NUM + r")")
    T["wbp.chae.m200"] = _one(wbp, r"within 200 pc \(clean\) f_multi = (" + NUM + r")")
    m = _m(wbp, r"delta = 0\.030 \+- 0\.019 at x0 = -9\.0 and (0\.088 \+- 0\.034) at x0 = (-10\.3)")
    T["wbp.chae.d80"], T["wbp.chae.x0"] = m.group(1), m.group(2)
    T["wbp.chae.d200"] = _one(wbp, r"within 200 pc \(clean\) f_multi = 0\.65, delta = 0\.034 \+- 0\.007 and (0\.109 \+- 0\.013)")
    T["wbp.hern.main"] = _one(wbp, r"Main sample (D < 125 pc), with a")
    T["wbp.chae.200why"] = _one(wbp, r"\"(The distance limit of 200 pc insures that two stars are separated more than 1 arcsec)\"")
    T["wbp.chae26.why"] = _one(wbp, r"d < 150 pc: \"(relatively nearby and thus have highest data qualities)\"")
    T["wbp.hern.comp"] = _one(wbp, r"with a (125-170 pc) comparison sample")
    T["wbp.hcc.lim"] = _one(wbp, r"423 pairs \"(within 130 pc of the sun)\"")
    T["wbp.c24.lim"] = _one(wbp, r"\| A14 \|[^|]+\| DR3 \| (within 130 pc) \|")
    T["wbp.chae26.lim"] = _one(wbp, r"36 pairs, (d < 150 pc)")
    T["wbp.banik.lim"] = _one(wbp, r"8,611 pairs (within 250 pc)")
    T["wbp.banik.fcb"] = _one(wbp, r"f_CB = (62\.81) \(")
    T["wbp.pitt.lim"] = _one(wbp, r"23,223 candidates, (d < 300 pc)")
    m = _m(wbp, r"at (d_h < 150 pc) without the ipd filter \"MOND is now 12× more likely than Newton\"")
    T["wbp.cook.150"] = m.group(1)
    T["wbp.cook.rec"] = _one(wbp, r"Recommended limit: (150 pc with an ipd_frac_multi_peak filter)")
    T["wbp.chae26.p"] = _one(wbp, r"P\(v-tilde > 1\.4\): (0\.053 in its d < 150 pc basic-cut sample, 0\.075 in a comparable 150 pc literature sample, 0\.108 in the full 300 pc literature sample)")
    T["wbp.she.ruwe"] = _one(wbp, r"\"RUWE detection success is (15 - 20%) higher\"")
    T["wbp.she.lims"] = _one(wbp, r"attributed to \"the closer (125 pc vs 300 pc) sample distance limit\"")
    T["wbp.elb.ruwe"] = _one(wbp, r"RUWE is \"(most sensitive to binaries that are nearby)\"")
    T["wbp.tally"] = _one(wbp, r"Tally \((\d+ entries)\): READ ON THE PAGE \d+; PARTLY READ \d+; NOT FOUND \d+\.")

    # ------------------------------------------------------------------ commits (origin/main only)
    def first_add(rel):
        out = git(root, "log", "origin/main", "--diff-filter=A", "--format=%H", "--", rel).decode().split()
        return out[-1][:10] if out else "none"
    for lid, (dd, code, pre) in LANES.items():
        C[f"{lid}.crit"] = first_add(dd + "FROZEN_CRITERIA.md")
        C[f"{lid}.code"] = first_add(dd + code)
        C[f"{lid}.pre"] = first_add(dd + pre)
        C[f"{lid}.res"] = first_add(dd + "RESULT.md")
    C["WBP1"] = first_add(WBP)
    C["WBD1C"] = first_add(RC)
    C["review"] = first_add(REV)
    C["pin"] = git(root, "rev-parse", "--short=10", PIN).decode().strip()

    for rel in SOURCES:
        R(rel)
    for rel in set(WS.values()):
        R(rel)
    old_bad = [rel for rel in sorted(raw) if subprocess.run(["git", "-C", root, "cat-file", "-e", f"{OLD_PIN}:{rel}"], capture_output=True).returncode == 0
               and git(root, "show", f"{OLD_PIN}:{rel}") != raw[rel] and rel not in (KIL1M, KIL1B)]
    if old_bad:
        raise RuntimeError(f"source changed between {OLD_PIN} and {PIN}: {old_bad}")
    if disk_bad:
        raise RuntimeError(f"source blob at {PIN} differs from the disk bytes: {disk_bad}")
    src = {rel: hashlib.sha256(raw[rel]).hexdigest() for rel in sorted(raw)}
    return dict(values=V, words=W, wsrc=WS, text=T, ftag=FTG, commits=C, refs=refs, sources=src, pin=PIN)


if __name__ == "__main__":
    root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    print(json.dumps(facts(root), indent=1, sort_keys=True, ensure_ascii=False))
