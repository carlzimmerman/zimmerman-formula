#!/usr/bin/env python3
"""GLN1 sources (DRAFT, NOT PUBLISHED): every number, lane word, short text and reference the quasar glide note quotes,
read from the lanes' committed files at the pinned public commit PIN (FROZEN_CRITERIA.md section 2) with
`git show PIN:path`. Each blob read must equal the file's bytes on disk; otherwise this script stops.

Stdlib only. Run as `python3 -I -B GLN1_sources.py` (any cwd); prints a JSON dict with keys
  values  {fact_id: float}   numbers (json by key; md / out by regular expression). Accelerations from QAC1's and MWD1's
                             json (SI) are multiplied by 1e10 once, here, so every acceleration is in 1e-10 m/s^2.
  words   {fact_id: str}     lane words, exactly as the lanes print them
  wsrc    {fact_id: path}    the file in which each word must appear verbatim (audit A4)
  text    {fact_id: str}     short quoted strings (statements, definitions, the acknowledgement, DOIs, creators)
  tsrc    {fact_id: path}    the file each text was read from (audit A11: QAC3 / QAC4 texts are PROVISIONAL)
  commits {fact_id: str}     lane commits on origin/main (git log origin/main)
  refs    [[key, source, printed fields, label]]  references: QAC4's per-entry status table (and table A's paper cell),
                             and the two Gaia lines exactly as WBD1 prints them
  sources {path: sha256}     every file read (its blob at PIN), repository-relative
  pin     str                PIN
`facts(root)` returns the same dict. No value is typed in. Bookkeeping only; interprets nothing; no new measurement.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, json, os, re, subprocess, sys

PIN = "38e43279fa"                         # origin/main as fetched before FROZEN_CRITERIA.md was committed
Q1 = "closure_2026_12_02/QAC1_quasar_solar_acceleration/"
Q2 = "closure_2026_12_04/QAC2_where_the_glide_excess_lives/"
Q3 = "closure_2026_12_04/QAC3_collaboration_glide_paper_read/READ.md"
Q4 = "closure_2026_12_04/QAC4_glide_prior_art/PRIOR_ART.md"
MW = "closure_2026_12_03/MWD1_milky_way_decision_design/"
MJ = "closure_2026_12_03/DR4MJ1_milky_way_joint_odds/"
MR = "closure_2026_12_04/MWR1_milky_way_rar_from_dr4/"
WBM = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1.zenodo.json"
WBT = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_wide_binary_distance_2026.tex"
RC = "closure_2026_12_04/WBD1C_reference_check/REFCHECK.md"
F1R = "closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_record.json"
XA1R = "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_record.json"
LANE_FILES = [Q1 + f for f in ("qac1_dr4.json", "qac1_dr4.out", "RESULT.md", "FROZEN_CRITERIA.md")] + \
             [Q2 + f for f in ("qac2_run.json", "qac2_run.out", "RESULT.md", "FROZEN_CRITERIA.md", "DEPARTURES.md")] + \
             [Q3, Q4, MW + "run/vc_r0_info.json", MW + "run/vc_r0_info.out", MW + "RESULT.md",
              MJ + "FROZEN_CRITERIA.md", MJ + "RESULT.md", MR + "mwr1_run.out", MR + "RESULT.md"]
RECORD_WIDE = [WBM, WBT, RC, F1R, XA1R]
SOURCES = LANE_FILES + RECORD_WIDE
NUM = r"[+-]?\d+(?:\.\d+)?"
R0S = ("8.122", "8.178", "8.275")
# References: (key, QAC4 per-entry status-table name, QAC4 table-A row whose paper cell is printed, or None). Order = the
# note's numbering. Every row of QAC4's per-entry table is listed (FROZEN_CRITERIA.md section 3 item 8).
REFS4 = (("GDR4", "Gaia DR4 (Klioner et al.) 2026", 14), ("AKH", "Akhmetov et al. 2026", 15), ("EDR3", "Gaia EDR3 2021", 10),
         ("TLG", "Titov, Lambert & Gontier 2011", 1), ("TL13", "Titov & Lambert 2013", 3),
         ("SEC", "Xu et al. 2012; MacMillan 2014; Titov & Lambert 2016", None), ("TD17", "Truebenbach & Darling 2017", 6),
         ("TK18", "Titov & Krasna 2018", 7), ("MAC19", "MacMillan et al. 2019 (WG8)", 8), ("ICRF3", "Charlot et al. 2020 (ICRF3)", 9),
         ("KOU", "Kouvelis et al. 2025", 11), ("NM26", "Nguyen & Murray 2026", 12), ("BOVY", "Bovy 2020/2021", None),
         ("REV", "Review 2501.04075", None), ("DR4AS", "Gaia DR4 astrometric solution", None),
         ("GR19", "GRAVITY 2019 (R0 8.178)", None), ("GR18", "GRAVITY 2018 (R0 8.122)", None),
         ("GR21", "GRAVITY 2021/2022 (R0 8.275 / 8.277)", None), ("RB20", "Reid & Brunthaler 2020", None),
         ("R19", "Reid et al. 2019", None), ("E19", "Eilers et al. 2019", None), ("S10", "Schoenrich et al. 2010", None),
         ("VC", "Poder et al. 2023; Fedorov et al. 2025; Feng et al. 2025; Zavada & Piska 2026", None),
         ("E20", "Eilers et al. 2020 (spirals)", None))
GAIA_REFS = (("GMIS", "The Gaia mission"), ("GREL", "Gaia Data Release 4: Content and properties"))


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
    return float(s.replace(",", "").replace("\u2212", "-"))


def q4_rows(t):
    """QAC4's per-entry status table: name -> (status, url cell)."""
    sec = t[t.index("## Per-entry status and URLs"):t.index("## What was not found")]
    return {m.group(1).strip(): (m.group(2).strip(), m.group(3).strip())
            for m in re.finditer(r"^\| ([^|]+) \| ([^|]+) \| ([^|]+) \|$", sec, re.M) if m.group(1).strip() not in ("Entry", "---")}


def q4_paper(t, n):
    """QAC4's table A, paper cell of row n."""
    return re.search(r"^\| " + str(n) + r" \| ([^|]+) \|", t, re.M).group(1).strip()


def ref_fields(name, status, urls, paper):
    """The fields printed for one reference: table A's paper cell (or the status table's name), then every arXiv id in
    the URL cell that the paper cell does not already carry; the label is the status cell, unchanged."""
    head = paper if paper else name
    ids = []
    for a in re.findall(r"arxiv\.org/(?:abs|html)/(\d{4}\.\d{4,5})", urls):
        if a not in ids and a not in head:
            ids.append(a)
    return head, ids, status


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
    V, W, WS, T, TS, C = {}, {}, {}, {}, {}, {}
    def text(k, rel, val):
        T[k] = val; TS[k] = rel

    # ------------------------------------------------------------------ QAC1: the record's DR4 glide (SI -> 1e-10 m/s^2)
    d = J(Q1 + "qac1_dr4.json")
    b = d["budget"]
    V["q1.g"] = d["score"]["g_R"] * 1e10
    for k in ("s_stat", "s_lmax", "s_mag", "s_floor", "s_total"):
        V["q1." + k] = b[k] * 1e10
    base = b["base"]
    V["q1.A"], V["q1.sA"] = base["A"], base["sA"]
    V["q1.ra"], V["q1.dec"], V["q1.l"], V["q1.b"] = base["ra"], base["dec"], base["l"], base["b"]
    V["q1.gphi"], V["q1.s_gphi"], V["q1.az"], V["q1.s_az"] = base["gphi"] * 1e10, base["s_gphi"] * 1e10, base["az"] * 1e10, base["s_az"] * 1e10
    V["q1.n_kept"], V["q1.n_of"] = float(base["n_kept"]), float(base["n_of"])
    for L in range(1, 9):
        V[f"q1.lmax.{L}"] = b["lmax"][str(L)]["gR"] * 1e10
    V["q1.bright"], V["q1.s_bright"] = b["bright"]["gR"] * 1e10, b["bright"]["s_gR"] * 1e10
    V["q1.faint"], V["q1.s_faint"] = b["faint"]["gR"] * 1e10, b["faint"]["s_gR"] * 1e10
    t = R(Q1 + "RESULT.md")
    m = _m(t, r"\*\*\\\|b\\\| > 30 deg\*\* \| \*\*(" + NUM + r") \+- (" + NUM + r")\*\*")
    V["q1.b30"], V["q1.s_b30"] = _num(m.group(1)), _num(m.group(2))
    m = _m(t, r"R1 rehearsal \(DR3\) \| A = (" + NUM + r") \+- (" + NUM + r") against Klioner\+21's (" + NUM + r") \+- (" + NUM + r")")
    V["q1.r1.A"], V["q1.r1.sA"], V["q1.r1.ref"], V["q1.r1.sref"] = (_num(x) for x in m.groups())
    V["q1.rows"] = _num(_one(R(Q1 + "qac1_dr4.out"), r"dr4: (\d+) rows read"))
    t = R(Q1 + "FROZEN_CRITERIA.md")
    V["q1.floor_pct"] = _num(_one(t, r"sigma_floor \(model side, the Sun's peculiar acceleration from non-axisymmetric pulls and the LMC\): (\d+) % of the measured g_R"))
    V["q1.lmax_base"] = _num(_one(t, r"\*\*Baseline l_max = (\d+)\.\*\*"))
    V["q1.clip"] = _num(_one(t, r"reject X_i > (" + NUM + r") x median\(X\)"))

    # ------------------------------------------------------------------ QAC2: where the excess lives (already 1e-10 m/s^2)
    d = J(Q2 + "qac2_run.json")
    out2 = Q2 + "qac2_run.out"
    W["q2.word"] = d["word"]; WS["q2.word"] = out2
    W["q2.J"] = d["J"]["word"]; WS["q2.J"] = out2
    W["q2.split"] = d["split_word"]; WS["q2.split"] = Q2 + "RESULT.md"
    W["q2.release"] = d["release_word"]; WS["q2.release"] = Q2 + "RESULT.md"
    V["q2.nsplit"] = float(len(d["table"]))
    V["q2.npow"] = float(sum(1 for r_ in d["table"] if r_["power"] >= 0.8))
    for j, r_ in enumerate(d["table"]):
        V[f"q2.t.{j}.D"], V[f"q2.t.{j}.z"], V[f"q2.t.{j}.power"] = r_["D"], r_["z"], r_["power"]
    V["q2.zmax"] = max(abs(r_["z"]) for r_ in d["table"])
    V["q2.zmax_pow"] = max(abs(r_["z"]) for r_ in d["table"] if r_["power"] >= 0.8)
    lg = d["largest"]
    V["q2.largest.z"], V["q2.largest.power"], V["q2.largest.D"] = lg["z"], lg["power"], lg["D"]
    text("q2.largest.part", Q2 + "qac2_run.json", lg["part"])
    p = d["paired"]
    V["q2.pair.g"], V["q2.pair.sd"], V["q2.pair.z"], V["q2.pair.power"] = p["g"][0], p["sd"][0], p["z"], p["power"]
    V["q2.pair.N"] = float(p["N"])
    V["q2.dr3.g"], V["q2.dr3.s"] = p["dr3_alone"]["gR"] * 1e10, p["dr3_alone"]["s_gR"] * 1e10
    V["q2.dr4.g"], V["q2.dr4.s"] = p["dr4_alone"]["gR"] * 1e10, p["dr4_alone"]["s_gR"] * 1e10
    for L in range(1, 7):
        V[f"q2.pair.lmax.{L}"] = p["ladder"][str(L)]
    V["q2.path2.D1"], V["q2.path2.D2"] = d["table"][0]["D"], d["path2"]["D2"]
    text("q2.path2", out2, _one(R(out2), r"same threshold decision (?:True|False) -> ([A-Z]+)"))
    V["q2.contam.min"] = min(c_["dgR"] for c_ in d["contamination"])
    V["q2.contam.max"] = max(c_["dgR"] for c_ in d["contamination"])
    t = R(Q2 + "FROZEN_CRITERIA.md")
    V["q2.zK"] = _num(_one(t, r"\*\*z_K = (" + NUM + r")\.\*\*"))
    V["q2.nmock"] = _num(_one(R(out2), r"z calibrated on (\d+) mocks"))
    V["q2.powline"] = _num(_one(t, r"\*\*A comparison with power < (" + NUM + r") carries no word\*\*"))
    V["q2.diffline"] = _num(_one(t, r"power = Phi\((" + NUM + r")e-10 / sd_mock\(D\) - z_K\)"))

    # ------------------------------------------------------------------ QAC3: the Collaboration's paper (PROVISIONAL)
    t = R(Q3)
    V["c3.n"] = _num(_one(t, r"\*\*Fitted sample: G\* <= 20\.5, ([0-9,]+) sources\*\*"))
    V["c3.Gcut"] = _num(_one(t, r"\*\*Fitted sample: G\* <= (" + NUM + r"),"))
    V["c3.lmax"] = _num(_one(t, r"\*\*Adopted l_max = (\d+)\*\*"))
    m = _m(t, r"\| g_X \(towards the Galactic centre\) \| (" + NUM + r") \+- (" + NUM + r") microarcsec/yr; a_X = (" + NUM + r") \+- (" + NUM + r") km/s/Myr \|")
    V["c3.gX"], V["c3.s_gX"], V["c3.aX"], V["c3.s_aX"] = (_num(x) for x in m.groups())
    m = _m(t, r"\| amplitude abs\(g\) \| (" + NUM + r") \+- (" + NUM + r") microarcsec/yr \|")
    V["c3.A"], V["c3.sA"] = _num(m.group(1)), _num(m.group(2))
    m = _m(t, r"\| \(l, b\) \| \((" + NUM + r") \+- " + NUM + r", (" + NUM + r") \+- " + NUM + r"\) deg")
    V["c3.l"], V["c3.b"] = _num(m.group(1)), _num(m.group(2))
    m = _m(t, r"EDR3: (" + NUM + r") \+- (" + NUM + r") \(DR4\) against (" + NUM + r") \+- (" + NUM + r") microarcsec/yr \(EDR3\); the difference, (" + NUM + r"), is (" + NUM + r") times the combined uncertainty")
    V["c3.edr3.dr4A"], _, V["c3.edr3.A"], V["c3.edr3.sA"], V["c3.edr3.diff"], V["c3.edr3.times"] = (_num(x) for x in m.groups())
    V["c3.K11"] = _num(_one(t, r"1 km/s/Myr = 1000 / \(10\^6 x 365\.25 x 86400\) = (" + NUM + r")e-11 m/s\^2\."))   # x 1e-11 m/s^2
    m = _m(t, r"a_X = 8\.46 x 3\.16881e-11 = (" + NUM + r")e-10; error 0\.20 x 3\.16881e-11 = (" + NUM + r")e-10\.")
    V["c3.aX_si"], V["c3.s_aX_si"] = _num(m.group(1)), _num(m.group(2))
    text("c3.one_error", Q3, _one(t, r"\*\*(only one error is given)\*\* \(bootstrap\)"))
    text("c3.not_mentioned", Q3, _one(t, r"- (Galactic circular speed, R0, Sgr A\*'s proper motion, the bar, spiral arms, non-equilibrium terms): \*\*not mentioned\*\*"))
    text("c3.edr3why", Q3, _one(t, r"The authors suspect (unaccounted systematics in the astrometry affecting the glide, its uncertainty, or both)"))
    text("c3.lmax_arb", Q3, _one(t, r"chosen (\"somewhat arbitrarily\")"))
    text("c3.lmc", Q3, _one(t, r"it departs from simple Galactic-potential models (\"in the general direction of the LMC and SMC\")"))

    # ------------------------------------------------------------------ QAC4: prior art and the printed expectation (PROVISIONAL)
    t = R(Q4)
    m = _m(t, r"\*\*-(" + NUM + r") \+- (" + NUM + r") km/s/Myr = (" + NUM + r") \+- (" + NUM + r") uas/yr\*\*")
    V["c4.exp"], V["c4.s_exp"], V["c4.exp_uas"], V["c4.s_exp_uas"] = (_num(x) for x in m.groups())
    V["c4.exp_R0"] = _num(_one(t, r"expected centripetal term from R0 = (" + NUM + r") \+- " + NUM + r" \(stat\)"))
    V["c4.sgra"] = _num(_one(t, r"the Sgr A\* proper motion -(" + NUM + r") \+- " + NUM + r" mas/yr along the plane \(Reid & Brunthaler 2020\)"))
    V["c4.vsun"] = _num(_one(t, r"the Schoenrich et al\. \(2010\) correction (" + NUM + r") \+- 2 km/s"))
    V["c4.exp_V"] = _num(_one(t, r"lane arithmetic: 4\.74047 x 6\.411 x 8\.178 - 12\.24 = (" + NUM + r") km/s"))
    m = _m(t, r"X component (" + NUM + r") % to (" + NUM + r") % about 6\.98")
    V["c4.nax_lo"], V["c4.nax_hi"] = _num(m.group(1)), _num(m.group(2))
    m = _m(t, r"\| Galactic bar \| about (" + NUM + r") \(most models\); (" + NUM + r") \(Perez-Villegas")
    V["c4.bar_lo"], V["c4.bar_hi"] = _num(m.group(1)), _num(m.group(2))
    V["c4.spiral"] = _num(_one(t, r"\| Spiral arms \| (" + NUM + r"), syst about"))
    m = _m(t, r"\| LMC \| (" + NUM + r") to (" + NUM + r") for")
    V["c4.lmc_lo"], V["c4.lmc_hi"] = _num(m.group(1)), _num(m.group(2))
    text("c4.dr4quote", Q4, _one(t, r"\"but (significantly higher than expected from the theoretical considerations in Sect\. 4 of)\" Gaia"))
    text("c4.dr4icrf", Q4, _one(t, r"the DR4 glide is \"(close to the value assumed by the ICRF3)\""))
    text("c4.dr4none", Q4, _one(t, r"\*\*(No number for the expectation, no sigma, and no explanation)\*\* in that paragraph"))
    m = _m(t, r"Maser-based estimates \"(point to somewhat lower values, from 4\.8 to 5\.4)\" uas/yr, against their (" + NUM + r") \+- (" + NUM + r")")
    text("c4.icrf_maser", Q4, m.group(1)); V["c4.icrf"], V["c4.s_icrf"] = _num(m.group(2)), _num(m.group(3))
    text("c4.mac", Q4, _one(t, r"the VLBI estimates (5\.1-6\.4 are described as close to independent estimates of 4\.8-5\.4 uas/yr from maser proper motions and parallaxes)"))
    text("c4.bovy_high", Q4, _one(t, r"\"Suffice it to say that (the observed value of a~ is at the high end of that implied by previous measurements of V0)\""))
    V["c4.bovyV"], V["c4.s_bovyV"] = (_num(x) for x in _m(t, r"\*\*V0 = (" + NUM + r") \+- (" + NUM + r") km/s\*\*").groups())
    text("c4.titov11", Q4, _one(t, r"\"(Within the error bars, the magnitude and the direction of the dipole component agree with predictions\.)\""))
    text("c4.td17", Q4, _one(t, r"detection \"(at a lower amplitude than expected or previously measured)\""))
    m = _m(t, r"with the IAU values V = 220 km/s, R = 8\.5 kpc the expected magnitude is (" + NUM + r") uas/yr")
    V["c4.tk_iau"] = _num(m.group(1))
    V["c4.tk"], V["c4.s_tk"] = (_num(x) for x in _m(t, r"Titov & Krasna's (" + NUM + r") \+- (" + NUM + r") is \+8\.3 %").groups())
    m = _m(t, r"acceleration \((" + NUM + r") \+- (" + NUM + r")\) e-10 m/s\^2 \| pixelised Galactic")
    V["c4.akh"], V["c4.s_akh"] = _num(m.group(1)), _num(m.group(2))
    text("c4.akh_word", Q4, _one(t, r"amplitude \"(consistent with previous determinations)\"; the 6\.4 deg offset"))
    text("c4.akh_why", Q4, _one(t, r"the 6\.4 deg offset from the GC is (attributed to the non-axisymmetric Galactic potential)"))
    m = _m(t, r"Poder et al\. 2023 \(A&A 676, A134\): (" + NUM + r") \+- " + NUM + r"; Fedorov et al\. 2025 \(MNRAS 2026\): (" + NUM + r") \+- " + NUM + r"; Feng et al\. 2025 \(Cepheids\): (" + NUM + r") \+- " + NUM + r"; Zavada & Piska 2026 \(Galaxies 14, 101\): (" + NUM + r") \+- ")
    vcs = [_num(x) for x in m.groups()]
    V["c4.vc_lo"], V["c4.vc_hi"] = min(vcs), max(vcs)
    V["c4.reidT"], V["c4.s_reidT"] = (_num(x) for x in _m(t, r"Theta0 = (" + NUM + r") \+- (" + NUM + r") km/s; Theta0 \+ V_sun").groups())
    text("c4.notfound_expl", Q4, _one(t, r"- (Any explanation of the excess: none was found in the DR4 paper or elsewhere)\."))
    text("c4.vertical_note", Q4, _one(t, r"\| Vertical \(disc\) \| (0\.15 \+- 0\.03) \(McMillan 2017\)"))
    m = _m(t, r"1 microarcsec/yr = (" + NUM + r")e-11 m/s\^2 = (" + NUM + r") km/s/Myr")
    V["c4.uas_si"], V["c4.uas_kmsmyr"] = _num(m.group(1)), _num(m.group(2))
    m = _m(t, r"against EDR3's expected 6\.98 \+- 0\.12 km/s/Myr is \*\*\+(" + NUM + r") %, (" + NUM + r") sigma\*\*")
    V["c4.la_pct"], V["c4.la_z"] = _num(m.group(1)), _num(m.group(2))
    rows4 = q4_rows(t)
    refs = []
    for key, name, arow in REFS4:
        st, urls = rows4[name]
        head, ids, label = ref_fields(name, st, urls, q4_paper(t, arow) if arow else None)
        refs.append([key, "PRIOR_ART.md per-entry table: " + name + ((" ; table A row " + str(arow)) if arow else ""), [head] + ["arXiv " + a for a in ids], label])

    # ------------------------------------------------------------------ MWD1: the record's own DR4 V_c(R0) (self-built)
    d = J(MW + "run/vc_r0_info.json")["rows"]
    for r0 in R0S:
        r_ = d[r0]; k = r0.replace(".", "")
        V[f"mw.{k}.R0"] = r_["R0_kpc"]
        V[f"mw.{k}.Vc"], V[f"mw.{k}.Vc_stat"], V[f"mw.{k}.Vc_syst"] = r_["Vc"], r_["stat"], r_["syst"]
        V[f"mw.{k}.g"], V[f"mw.{k}.g_stat"], V[f"mw.{k}.g_syst"] = r_["Vc2_over_R0"] * 1e10, r_["Vc2_over_R0_stat"] * 1e10, r_["Vc2_over_R0_syst"] * 1e10
        V[f"mw.{k}.vy"], V[f"mw.{k}.vyd"] = r_["vy_sun"], r_["vy_minus_Vc"]
    V["mw.syst.vy"] = d["8.178"]["syst_halves"]["vy"]
    t = R(MW + "RESULT.md")
    V["mw.vglide"] = _num(_one(t, r"a centripetal acceleration of 2\.668e-10 m/s\^2 corresponds to V_c = (" + NUM + r") km/s at 8\.178 kpc"))
    text("mw.notgaia", MW + "RESULT.md", _one(t, r"\*\*(Not a Gaia-only number)\.\*\*"))
    text("mw.selfbuilt", MW + "RESULT.md", _one(t, r"(Self-built only); not blind to SB1's curve"))
    text("mw.moves", MW + "RESULT.md", _one(t, r"(V_c\(R0\) moves one-for-one with the adopted v_y), which comes from SB1's frame \(Sgr A\* based\)"))
    text("mw.assume", MW + "RESULT.md", _one(t, r"\*\*Assumptions:\*\* (axisymmetry, steady state, and the section 4 drift terms, each bracketed)\."))

    # ------------------------------------------------------------------ DR4MJ1 and MWR1: why it matters to the record
    t = R(MJ + "FROZEN_CRITERIA.md")
    text("mj.reason", MJ + "FROZEN_CRITERIA.md", _one(t, r"so (the mapping g_R = V_c\^2 / R0 that turns the glide into a model prediction is in doubt)"))
    t = R(MJ + "RESULT.md")
    text("mj.selfbuilt", MJ + "RESULT.md", _one(t, r"\*\*(The rotation curve and the vertical force are self-built by this project) and so"))
    V["mr.pct"] = _num(_one(R(MR + "mwr1_run.out"), r"\(the glide sits \+(\d+) % above V_c\^2 / R of the nearest headline bin\)"))

    # ------------------------------------------------------------------ record-wide: creators, licence, DOIs, Gaia text and lines
    wm = json.loads(R(WBM))["metadata"]
    T["wbd1.creators"] = json.dumps(wm["creators"], ensure_ascii=False, sort_keys=True); TS["wbd1.creators"] = WBM
    T["wbd1.license"] = wm["license"]; TS["wbd1.license"] = WBM
    T["wbd1.related"] = json.dumps([r_["identifier"] for r_ in wm["related_identifiers"]]); TS["wbd1.related"] = WBM
    T["wbd1.author_tex"] = _one(R(WBT), r"(\\author\{Carl P\.\\ Zimmerman\\\\ \\small Briar Creek Tech\})"); TS["wbd1.author_tex"] = WBT
    wt = R(WBT)
    ack = wt[wt.index("\\section*{Acknowledgements}\n") + len("\\section*{Acknowledgements}\n"):wt.index("\n\n\\section*{References")]
    T["ack_tex"] = ack; TS["ack_tex"] = WBT
    rc = R(RC)
    rc_tex = rc[rc.index("LaTeX version as given on the same page:"):].split("```\n", 1)[1].split("```")[0].rstrip("\n")
    if rc_tex != ack:
        raise RuntimeError("WBD1's printed acknowledgement differs from REFCHECK.md's LaTeX version")
    T["ack_plain"] = rc[rc.index("**Acknowledgement text**"):].split("\n> ", 1)[1].split("\n")[0].strip(); TS["ack_plain"] = RC
    for key, title in GAIA_REFS:
        line = [l for l in wt.splitlines() if l.startswith("\\item Gaia Collaboration") and title in l][0]
        T[f"wbd1.ref.{key}"] = line; TS[f"wbd1.ref.{key}"] = WBT
        refs.append([key, "WBD1 TeX reference line (" + title + ")", [line], "as WBD1 prints it"])
    T["doi.first1"] = json.loads(R(F1R))["doi"]; TS["doi.first1"] = F1R
    T["doi.xa1"] = json.loads(R(XA1R))["doi"]; TS["doi.xa1"] = XA1R

    # ------------------------------------------------------------------ commits (origin/main only)
    def first_add(rel):
        out = git(root, "log", "origin/main", "--diff-filter=A", "--format=%H", "--", rel).decode().split()
        return out[-1][:10] if out else "none"
    for key, rel in (("QAC1.crit", Q1 + "FROZEN_CRITERIA.md"), ("QAC1.res", Q1 + "RESULT.md"), ("QAC2.crit", Q2 + "FROZEN_CRITERIA.md"),
                     ("QAC2.code", Q2 + "qac2_run.py"), ("QAC2.res", Q2 + "RESULT.md"), ("QAC3", Q3), ("QAC4", Q4),
                     ("MWD1.vc", MW + "run/vc_r0_info.out"), ("DR4MJ1.res", MJ + "RESULT.md"), ("MWR1.res", MR + "RESULT.md")):
        C[key] = first_add(rel)
    C["pin"] = git(root, "rev-parse", "--short=10", PIN).decode().strip()

    for rel in SOURCES:
        R(rel)
    for rel in set(WS.values()) | set(TS.values()):
        R(rel)
    if disk_bad:
        raise RuntimeError(f"source blob at {PIN} differs from the disk bytes: {disk_bad}")
    src = {rel: hashlib.sha256(raw[rel]).hexdigest() for rel in sorted(raw)}
    return dict(values=V, words=W, wsrc=WS, text=T, tsrc=TS, commits=C, refs=refs, sources=src, pin=PIN)


if __name__ == "__main__":
    root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    print(json.dumps(facts(root), indent=1, sort_keys=True, ensure_ascii=False))
