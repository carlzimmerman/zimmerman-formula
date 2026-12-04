#!/usr/bin/env python3
"""OORT1E sources (DRAFT, NOT FILED): every number, lane word and short text the erratum quotes, read from the lanes'
committed files at the pinned commit PIN (FROZEN_CRITERIA.md section 3) with `git show PIN:path`.

Stdlib only. Run as `python3 -I -B OORT1E_sources.py` (any cwd); prints a JSON dict with keys
  values  {fact_id: float}   numbers (json by key; md / out by regular expression)
  words   {fact_id: str}     lane words, exactly as the lanes print them
  wsrc    {fact_id: path}    the file in which each word must appear verbatim (audit A4)
  text    {fact_id: str}     short quoted strings (ranges, definitions, catalogue descriptions, DOIs)
  commits {fact_id: str}     criteria / amendment / result commits (git log at PIN and on origin/main)
  v1files [{name, md5, size}] the August record's files as Zenodo listed them (anonymous read of 2026-12-02)
  sources {path: sha256}     every file read (its bytes at PIN), repository-relative
`facts(root)` returns the same dict. No value is typed in. Bookkeeping only; interprets nothing; no new measurement.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib, json, os, re, subprocess, sys

PIN = "90e9f2b914"
C3 = "closure_2026_12_03/"
O1 = C3 + "OORT1_oort_cloud_efe_test/"
O3D = C3 + "OORT3D_comet_selection_design/"
O4 = C3 + "OORT4_first_observation_selection_test/"
NOTE = "opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md"
NOTE_META = "opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.zenodo.json"
ZREC = "closure_2026_12_02/DR4FRZ_freeze_proof/zenodo_records.json"
KIL1_META = "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json"
STANDING, RETRACTIONS = "STANDING.md", "RETRACTIONS.md"
SOURCES = [NOTE, NOTE_META, O1 + "FROZEN_CRITERIA.md", O1 + "RESULT.md", O1 + "oort1_data_result.json",
           O1 + "oort1_data_orig_result.json", O1 + "oort1_data_code_result.json", O1 + "oort1_fwd_summary.json",
           O1 + "oort1_a2_forecast.out", O1 + "AMENDMENT_A2_CODE_CATALOGUE.md", O1 + "FETCH_LOG.md",
           O3D + "RESULT.md", O4 + "oort4_result.json", O4 + "RESULT.md", STANDING, RETRACTIONS, ZREC, KIL1_META]
RECORD_WIDE = (STANDING, RETRACTIONS, ZREC)          # audit A3: quoted text must still be there at HEAD
FT = ("canonical", "alt")
V1_ID = "21966646"


def git(root, *args):
    r = subprocess.run(["git", "-C", root] + list(args), capture_output=True)
    if r.returncode != 0:
        raise RuntimeError("git " + " ".join(args) + " failed")
    return r.stdout


def _flat(t):
    return " ".join(t.split())


def _one(text, pat, g=1):
    m = re.search(pat, _flat(text))
    if not m:
        raise KeyError(f"pattern not found: {pat!r}")
    return m.group(g)


def _num(s):
    return float(s.replace(",", "").replace("−", "-"))


def facts(root):
    raw = {}
    def R(rel):
        if rel not in raw:
            raw[rel] = git(root, "show", f"{PIN}:{rel}")
        return raw[rel].decode("utf-8")
    J = lambda rel: json.loads(R(rel))
    V, W, WS, T, C = {}, {}, {}, {}, {}

    # ------------------------------------------------------------------ the August note (version 1)
    n = R(NOTE)
    m = re.search(r"B_∥ = (1\.\d+), B_⊥ = (1\.\d+)", _flat(n))
    V["v1.Bpar"], V["v1.Bperp"] = float(m.group(1)), float(m.group(2))
    V["v1.spike_pct"] = _num(_one(n, r"- a \*\*~(\d+)%\*\* modulation of the spike position"))
    V["v1.rate_pct"] = _num(_one(n, r"- a \*\*~(\d+)%\*\* modulation of the injection rate"))
    V["v1.ratio"] = _num(_one(n, r"\(∝ B_∥/B_⊥ = (1\.\d+)\)"))
    V["v1.geff_pct"] = _num(_one(n, r"\(≈ \+(\d+)% at ν = 1\.4732\)"))
    m = re.search(r"\*\*ν₀-dependent: (\d+\.\d)% at the charge floor, (\d+\.\d)% at the ceiling\*\*", _flat(n))
    V["v1.floor_pct"], V["v1.ceil_pct"] = float(m.group(1)), float(m.group(2))
    m = re.search(r"r_M ≈ ([\d,]+) AU \(canonical footing; ([\d,]+) alt\)", _flat(n))
    V["v1.rM.canonical"], V["v1.rM.alt"] = _num(m.group(1)), _num(m.group(2))
    m = re.search(r"\(measured (0\.\d+) ± (0\.\d+)\)", _flat(n))
    V["v1.kappa"], V["v1.kappa_sig"] = float(m.group(1)), float(m.group(2))
    for k, s in (("v1.q.stated", "stated not derived"), ("v1.q.free", "free cross-check"),
                 ("v1.q.hundreds", "hundreds of quality orbits"), ("v1.q.fixed17", "Constant-a₀ MOND predicts a fixed 17%"),
                 ("v1.q.kernel", "The kernel-level prediction of §2 therefore *is* the framework's prediction")):
        if s not in _flat(n):
            raise KeyError(s)
        T[k] = s.replace("a₀", "a0").replace("§", "section ").replace("*", "")
    meta1 = J(NOTE_META)["metadata"]
    T["v1.title"] = meta1["title"]

    # ------------------------------------------------------------------ OORT1 frozen criteria, section 1 and 2
    c = R(O1 + "FROZEN_CRITERIA.md")
    m = re.search(r"canonical B_par (1\.\d+), B_perp (1\.\d+), delta (0\.\d+); alt B_par (1\.\d+), B_perp (1\.\d+), delta (0\.\d+)", _flat(c))
    for j, ft in enumerate(FT):
        V[f"o1.Bpar.{ft}"], V[f"o1.Bperp.{ft}"], V[f"o1.delta.{ft}"] = (float(m.group(3 * j + 1)), float(m.group(3 * j + 2)), float(m.group(3 * j + 3)))
    m = re.search(r"at r = ([\d,]+-[\d,]+) AU the tangential force at theta = (\d+) deg is about (0\.\d+-0\.\d+) of the Sun's Newtonian pull", _flat(c))
    T["o1.torque_r"], T["o1.torque_theta"], T["o1.torque_frac"] = m.group(1), m.group(2), m.group(3)
    m = re.search(r"orbit-averaged about (\d+) times the Galactic vertical tide's torque at a = ([\d,]+) AU", _flat(c))
    T["o1.torque_x"], T["o1.torque_a"] = m.group(1), m.group(2)
    T["o1.shift"] = _one(c, r"1/a of arriving comets by (-\d\.\de-\d) AU\^-1 \(canonical\)")
    m = re.search(r"Oort A (\d+\.\d), B (-\d+\.\d) km/s/kpc, midplane density (0\.\d+) Msun/pc\^3", _flat(c))
    T["o1.oortA"], T["o1.oortB"], T["o1.rho"] = m.group(1), m.group(2), m.group(3)
    T["o1.reservoir"] = _one(c, r"Reservoir N\(a\) ~ a\^-1\.5 for true a in ([\d,]+-[\d,]+) AU")
    T["o1.rc"] = _one(c, r"joined at r_c \(about ([\d,]+) AU on both footings")
    T["o1.formB_Q2"] = _one(c, r"Q2 at 1\.9e-34 s\^-2, (\de-\d) of the unscreened value")
    T["o1.Lstar"] = _one(c, r"the screen \(L\* (\d+) pc\)")
    V["o1.CMAX"] = _num(_one(c, r"C_MAX = (0\.\d+), the frozen ceiling"))

    # ------------------------------------------------------------------ OORT1 RESULT.md
    r1 = R(O1 + "RESULT.md")
    m = re.search(r"\| Newton \(Galactic tide\) \| both \| (\+0\.\d+) \|", _flat(r1)); T["o1.Vsky.newton"] = m.group(1)
    T["o1.Vsky.formB"] = _one(r1, r"\| form B \(screened, L\* 24 pc\) \| both \| (\+0\.\d+) \|")
    T["o1.Vsky.U.canonical"] = _one(r1, r"\| unscreened law \| canonical \| (\+0\.\d+) \|")
    T["o1.Vsky.U.alt"] = _one(r1, r"\| unscreened law \| alt \| (\+0\.\d+) \|")
    m = re.search(r"\| slight boost \(OORT1's reading, gamma 1\.08\) \| canonical / alt \| (\+0\.\d+) / (\+0\.\d+) \|", _flat(r1))
    T["o1.Vsky.S.canonical"], T["o1.Vsky.S.alt"] = m.group(1), m.group(2)
    m = re.search(r"N = 100: (0\.\d+-0\.\d+); N = 300: (0\.\d+-0\.\d+); N = 1,000: (\d\.\d+) of mocks", _flat(r1))
    T["o1.pow100"], T["o1.pow300"], T["o1.pow1000"] = m.group(1), m.group(2), m.group(3)
    T["o1.falsealarm"] = _one(r1, r"Newton plus selection false alarm: (0\.\d+) at every N")
    T["o1.Ngate"] = _one(r1, r"The gate crosses near N = (\d+)\.")
    T["o1.slight_gamma"] = _one(c, r"with gamma_WB = (1\.\d+) \(range")
    if "This is a reading, not the note's computation" not in _flat(c):
        raise KeyError("slight-boost reading")

    # ------------------------------------------------------------------ the three catalogue runs (json)
    dj = J(O1 + "oort1_data_result.json")
    V["jpl.N"] = float(dj["N"])
    for ft in FT:
        V[f"jpl.{ft}.power"] = float(dj["power_seen3"][ft])
        W[f"jpl.word.{ft}"] = dj["words"][ft]["word"]; WS[f"jpl.word.{ft}"] = O1 + "RESULT.md"
    da = J(O1 + "oort1_data_orig_result.json")
    V["a1.N"] = float(da["primary"]["N"])
    for ft in FT:
        V[f"a1.{ft}.power"] = float(da["primary"]["power_seen3"][ft])
        W[f"a1.word.{ft}"] = da["primary"]["readings"][ft]["word"]; WS[f"a1.word.{ft}"] = O1 + "RESULT.md"
    dc = J(O1 + "oort1_data_code_result.json")
    p = dc["primary"]
    V["code.N"], V["code.V"], V["code.sigma"] = float(p["N"]), p["V"], p["sigma"]
    V["code.VN"], V["code.floor"] = p["V_newton_formB"], p["newton_floor"]
    V["code.U.canonical"], V["code.U.alt"] = p["predictions"]["U_can"], p["predictions"]["U_alt"]
    V["code.ctrl.N"] = float(dc["control"]["N"])
    V["code.ctrl.V"], V["code.ctrl.sigma"], V["code.B"] = dc["control"]["V_ctrl"], dc["control"]["sigma_ctrl"], dc["control"]["B"]
    V["code.VminusB"] = p["V_minus_B"]
    V["code.of87"] = float(dc["counts"]["of the 87 among kept"])
    V["code.rows"] = float(dc["comets"])
    for ft in FT:
        f_ = p["footings"][ft]
        V[f"code.{ft}.power"] = float(f_["power_seen3"])
        for k, kk in (("dN", "d_newton_formB"), ("dfloor", "d_newton_floor"), ("dU", "d_unscreened")):
            V[f"code.{ft}.{k}"] = f_["V"][kk]
            V[f"code.{ft}.{k}_VB"] = f_["V-B"][kk]
        W[f"code.word.{ft}"] = f_["word"]; WS[f"code.word.{ft}"] = O1 + "RESULT.md"
        W[f"code.info_word.{ft}"] = f_["frozen_word_on_V_alone_for_information"]; WS[f"code.info_word.{ft}"] = O1 + "RESULT.md"
        s_ = dc["second_not_in_87"]
        V[f"code2.{ft}.power"] = float(s_["footings"][ft]["power_seen3"])
        W[f"code2.word.{ft}"] = s_["footings"][ft]["word"]; WS[f"code2.word.{ft}"] = O1 + "RESULT.md"
    V["code2.N"] = float(dc["second_not_in_87"]["N"])
    fw = J(O1 + "oort1_fwd_summary.json")
    V["fwd.newton.frac"] = fw["fwd_newton"]["frac_inva_negative"]
    for ft in FT:
        V[f"fwd.U.{ft}.frac"] = fw[f"fwd_unscreened_{ft}"]["frac_inva_negative"]
    V["fwd.ncloud"] = _num(_one(r1, r"forward integration of a ([\d,]+)-comet cloud"))

    # ------------------------------------------------------------------ A2's selection caveat
    a2f = R(O1 + "oort1_a2_forecast.out")
    V["a2.U.none"] = _num(_one(a2f, r"none Newton V \+0\.\d+ unscreened V (\+0\.\d+)"))
    V["a2.U.plane30"] = _num(_one(a2f, r"Galactic plane \|b\|<15, 30 % lost Newton V \+0\.\d+ unscreened V (\+0\.\d+)"))
    a2 = R(O1 + "AMENDMENT_A2_CODE_CATALOGUE.md")
    T["a2.loss"] = _one(a2, r"with (30 %) of comets lost where the perihelion direction lies at \|b\| < 15 deg")
    T["a2.rule"] = "A2 replaced that rule before the data, so it is not the word"
    if T["a2.rule"] not in _flat(r1):
        raise KeyError("a2.rule")

    # ------------------------------------------------------------------ OORT3D (design; transfer only)
    r3 = R(O3D + "RESULT.md")
    W["o3d.word"] = _one(r3, r"\*\*Frozen word: (NO WORD), on both footings"); WS["o3d.word"] = O3D + "RESULT.md"
    V["o3d.maxN"] = _num(_one(r3, r"\(largest class-N mean (\+0\.\d+)\)"))
    V["o3d.maxO"] = _num(_one(r3, r"\(largest class-O mean (\+0\.\d+)\)"))

    # ------------------------------------------------------------------ OORT4 (first-observation positions)
    d4 = J(O4 + "oort4_result.json")
    V["o4.n"] = float(d4["H2"]["n"]); V["o4.O"] = float(d4["H2"]["O"]); V["o4.E"] = d4["H2"]["E"]
    V["o4.T2"], V["o4.sigma"] = d4["H2"]["T"], d4["H2"]["sigma"]
    for ft in FT:
        f_ = d4["footings"][ft]
        W[f"o4.word.{ft}"] = f_["word"]; WS[f"o4.word.{ft}"] = O4 + "RESULT.md"
        V[f"o4.{ft}.dEb"], V[f"o4.{ft}.dEa"] = f_["d_from_E_b"], f_["d_from_E_a"]
        V[f"o4.{ft}.Eb"], V[f"o4.{ft}.Ea"] = f_["E_b"], f_["E_a"]
        s6 = d4["section6_information_only"][ft]
        V[f"o4.{ft}.BT"], V[f"o4.{ft}.VmBT"] = s6["B_T"], s6["V_minus_B_T"]
        V[f"o4.{ft}.dU_VmBT"], V[f"o4.{ft}.dfloor_VmBT"] = s6["d_unscreened_at_V_minus_B_T"], s6["d_newton_floor_at_V_minus_B_T"]
        W[f"o4.s6word.{ft}"] = s6["A2_rule_would_be_word_on_interval"]; WS[f"o4.s6word.{ft}"] = O4 + "RESULT.md"
    r4 = R(O4 + "RESULT.md")
    T["o4.width"] = _one(r4, r"first observed within (15) deg of the Galactic plane")

    # ------------------------------------------------------------------ kappa (STANDING.md, correction of 2026-10-19)
    st = R(STANDING)
    m = re.search(r"\*\*0\.551 ± 0\.043:\*\* it mixed H₀ conventions and held the bulge M/L fixed\. The H₀-consistent value is (0\.\d+) ± (0\.\d+)\.", _flat(st))
    V["k.h0"], V["k.h0_sig"] = float(m.group(1)), float(m.group(2))
    m = re.search(r"The current combined value is κ = (0\.\d+) ± (0\.\d+) \(\[`CFG493`\]", _flat(st))
    V["k.comb"], V["k.comb_sig"] = float(m.group(1)), float(m.group(2))
    T["k.quote"] = "it mixed H₀ conventions and held the bulge M/L fixed"
    T["k.ret"] = "ERROR BAR UNDERSTATED"
    if T["k.ret"] not in _flat(R(RETRACTIONS)):
        raise KeyError("k.ret")

    # ------------------------------------------------------------------ the August deposit (Zenodo's own listing)
    z = J(ZREC)["records"][V1_ID]
    T["v1.doi"], T["v1.conceptdoi"], T["v1.version"], T["v1.date"] = z["doi"], z["conceptdoi"], z["version"], z["publication_date"]
    V["v1.depid"] = float(z["id"])
    if z["title"] != T["v1.title"]:
        raise KeyError("v1 title differs between the record listing and the metadata file")
    V1F = [dict(name=f["key"], md5=f["checksum"].replace("md5:", ""), size=int(f["size"])) for f in z["files"]]
    V["v1.nfiles"] = float(len(V1F))
    T["pin"] = PIN
    km = J(KIL1_META)["metadata"]                       # author block and licence, copied exactly from KIL1
    T["kil1.creators"], T["kil1.license"] = json.dumps(km["creators"], ensure_ascii=False), km["license"]

    # ------------------------------------------------------------------ catalogue descriptions (FETCH_LOG.md, verbatim)
    fl = _flat(R(O1 + "FETCH_LOG.md"))
    for k, s in (("ref.jpl.name", "NASA/JPL SBDB (Small-Body DataBase) Query API"), ("ref.jpl.ver", "version 1.0"),
                 ("ref.jpl.url", "https://ssd-api.jpl.nasa.gov/sbdb_query.api"),
                 ("ref.a1.name", "J/MNRAS/472/4634 (Krolikowska+ 2017, large-perihelion Oort-spike comets)"),
                 ("ref.a1.host", "served by the CfA VizieR mirror"),
                 ("ref.code.name", "CODE, Catalogue of Cometary Orbits and their Dynamical Evolution (Krolikowska and Dybczynski), ver 3.4.0"),
                 ("ref.code.date", "(2025-07-31, as the site's footer states)"), ("ref.code.host", "apollo.astro.amu.edu.pl")):
        if s not in fl:
            raise KeyError(s)
        T[k] = s

    # ------------------------------------------------------------------ commits (git log at PIN; origin/main where it holds the same blob)
    def first(rev, rel):
        out = git(root, "log", rev, "--diff-filter=A", "--format=%h", "--", rel).decode().split()
        return out[-1] if out else ""
    def last(rev, rel):
        return git(root, "log", "-1", rev, "--format=%h", "--", rel).decode().strip()
    for key, rel, fn in (("OORT1.crit", O1 + "FROZEN_CRITERIA.md", first), ("OORT1.A1", O1 + "AMENDMENT_A1_ORIGINAL_ORBITS.md", first),
                         ("OORT1.A2", O1 + "AMENDMENT_A2_CODE_CATALOGUE.md", first), ("OORT1.A3", O1 + "AMENDMENT_A3_TEXT_EXPORT_ONLY.md", first),
                         ("OORT1.res", O1 + "RESULT.md", last), ("OORT3D.res", O3D + "RESULT.md", last),
                         ("OORT4.crit", O4 + "FROZEN_CRITERIA.md", first), ("OORT4.res", O4 + "RESULT.md", last)):
        C[key + "_local"] = fn(PIN, rel)
        C[key] = fn("origin/main", rel)

    src = {rel: hashlib.sha256(raw[rel]).hexdigest() for rel in sorted(raw)}
    return dict(values=V, words=W, wsrc=WS, text=T, commits=C, v1files=V1F, sources=src, pin=PIN)


if __name__ == "__main__":
    root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    print(json.dumps(facts(root), indent=1, sort_keys=True, ensure_ascii=False))
