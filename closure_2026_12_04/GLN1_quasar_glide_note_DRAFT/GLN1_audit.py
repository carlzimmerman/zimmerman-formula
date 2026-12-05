#!/usr/bin/env python3
"""GLN1 deposit kit (DRAFT, NOT PUBLISHED), step 2: audit; with --twin, the planted errors that must make it fail.

  caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_audit.py         -> GLN1_audit.out
  caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_audit.py --twin  -> GLN1_audit_MUTATE.out

Run after the kit is committed (A3 compares the kit's own source files with HEAD). Checks (FROZEN_CRITERIA.md section 5):
 A1 build FINAL; A2 facts re-read in a fresh process equal GLN1_facts.json; A3 sources: facts sha256 = blob at PIN = disk,
 PIN on origin/main, every commit named (note, manifest) is an ancestor of origin/main, kit sources = HEAD; A4 lane words
 verbatim in their files; A5 derived values recomputed by this file's own code; A6 printed needles re-format from the facts
 and appear in the PDF text; A7 Lean literals = facts and printed roundings, compile ties, compile clean, mutant fails on
 every theorem; A8 page one: status words and labels before the summary; A9 no forbidden word in the note's prose, PDF or
 metadata; no home path, username or e-mail address in kit, PDF, metadata or archive; the record's reserved words only in
 the closing line; A10 archive = manifest = bytes, cited files at public commits, no owner words or data paths archived,
 metadata a NEW standalone record with WBD1's creators, licence and related identifiers; A11 placement (refill equality;
 sigma rule; every line with a web-derived key says PROVISIONAL); A12 second extraction route for json values; A13 strict
 number check; A14 references against QAC4's per-entry table (fields and labels) and WBD1's two Gaia lines; A15 pages,
 title, DRAFT labels; A16 the Gaia acknowledgement character for character; A17 the disclosure section; A18 the
 metadata description (D2).
Twins (each must fail at least one check): a wrong number, a wrong sigma distance, a value placed with a wrong sigma, a
missing PROVISIONAL label, a reference field that differs from the look-up file, an unpinned source, a Lean literal moved,
two values swapped, a forbidden word, a stray number, a commit not on the public branch, one character of the
acknowledgement, a reserved word outside the closing line. Nothing is deposited; Zenodo is never contacted; no token is read.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, hashlib, io, json, math, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = "GLN1_quasar_glide_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "GLN1_archive_2026.zip"
Q1J = "closure_2026_12_02/QAC1_quasar_solar_acceleration/qac1_dr4.json"
Q2J = "closure_2026_12_04/QAC2_where_the_glide_excess_lives/qac2_run.json"
MWJ = "closure_2026_12_03/MWD1_milky_way_decision_design/run/vc_r0_info.json"
Q4 = "closure_2026_12_04/QAC4_glide_prior_art/PRIOR_ART.md"
WBM = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1.zenodo.json"
WBT = "closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_wide_binary_distance_2026.tex"
RCK = "closure_2026_12_04/WBD1C_reference_check/REFCHECK.md"
RC2 = "closure_2026_12_04/GLN1C_reference_check/REFCHECK.md"
DIAC = (("Krasna", "Krásná"), ("Schoenrich", "Schönrich"), ("Poder", "Põder"), ("Piska", "Píška"), ("Korzynski", "Korzyński"))
KIT_SRC = ("FROZEN_CRITERIA.md", "DEPARTURES.md", "REVIEW_RESPONSE.md", "GLN1_sources.py", "GLN1_note_body.tex", "GLN1_build.py", "GLN1_audit.py", "GLN1_publish.py",
           "GLN1_publish_refusal_test.py", "README.md")
FORBID = ("cold dark matter", "confirm", "support", "rules out", "ruled out", "rule out", "closes", "closed the", "proves",
          "proven", "prove ", "favour", "favor", "disfavour", "we adopt", "is adopted here", "discovery of", "we discover")
RESERVED = ("kappa", "5.41", "FITTED", "pooled", "Rule 6", "P9", "ADOPTED")
WEB_PREFIX = ("c3.", "c4.", "rc2.", "d.w_", "d.exp_", "d.col_", "d.r2.", "d.r3.", "d.r4.", "d.vd2", "d.colrec", "d.pct_", "d.z_")
# Typed numbers allowed in the PDF text (A13): labels, definitions and dates, not measurements; each with its reason.
TYPED_DEC = {"5.41": "the record's standard closing line", "1/2": "the record's standard closing line"}
TYPED_INT = {"2026": "the date", "2009": "year of Reid et al. (2009), whose values Titov & Krasna used, as QAC4 names them"}
_USER = re.escape(os.path.basename(os.path.expanduser("~"))).encode()
HOME = re.compile(rb"/Use" rb"rs/|/ho" rb"me/[a-z]|[A-Za-z]:\\\\Use" rb"rs|" + _USER + rb"|[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[a-z]{2,}")
OWNER_PAT = re.compile(r"(?:owner's words:?|owner:|owner typed|owner's typed words in its chat:|relaying the owner's|[Oo]wner's words, \d{4}-\d\d-\d\d[^:]*:)\s*(?:\*\*)?\s*(?:>\s*)?\"([^\"]{2,120})\"|\"([Yy]es[ ,][^\"]{0,80})\"|on the owner's words \"")


# Second route for every value read from a markdown or text file (finding 14): (file, verbatim context with the value in [[ ]]),
# written by hand from the files at the pin. The audit checks that the context (brackets removed) is in the flattened blob at
# the pin and that the bracketed literal equals the fact.
P_Q1 = "closure_2026_12_02/QAC1_quasar_solar_acceleration/"
P_Q2 = "closure_2026_12_04/QAC2_where_the_glide_excess_lives/"
P_Q3 = "closure_2026_12_04/QAC3_collaboration_glide_paper_read/READ.md"
P_Q4 = "closure_2026_12_04/QAC4_glide_prior_art/PRIOR_ART.md"
P_MW = "closure_2026_12_03/MWD1_milky_way_decision_design/"
EXPECT = {
    "c3.A": (P_Q3, "| amplitude abs(g) | [[5.83]] +- 0.14 microarcsec/yr |"), "c3.sA": (P_Q3, "| amplitude abs(g) | 5.83 +- [[0.14]] microarcsec/yr |"),
    "c3.Gcut": (P_Q3, "**Fitted sample: G* <= [[20.5]], 1,677,317 sources**"), "c3.n": (P_Q3, "**Fitted sample: G* <= 20.5, [[1,677,317]] sources**"),
    "c3.K11": (P_Q3, "= 1000 / (10^6 x 365.25 x 86400) = [[3.16881]]e-11 m/s^2"),
    "c3.aX": (P_Q3, "a_X = [[8.46]] +- 0.20 km/s/Myr |"), "c3.s_aX": (P_Q3, "a_X = 8.46 +- [[0.20]] km/s/Myr |"),
    "c3.aX_si": (P_Q3, "a_X = 8.46 x 3.16881e-11 = [[2.6808]]e-10"), "c3.s_aX_si": (P_Q3, "error 0.20 x 3.16881e-11 = [[0.0634]]e-10"),
    "c3.aY": (P_Q3, "a_Y = [[-0.27]] +- 0.24 km/s/Myr |"), "c3.s_aY": (P_Q3, "a_Y = -0.27 +- [[0.24]] km/s/Myr |"),
    "c3.aZ": (P_Q3, "a_Z = [[-0.48]] +- 0.29 km/s/Myr |"), "c3.s_aZ": (P_Q3, "a_Z = -0.48 +- [[0.29]] km/s/Myr |"),
    "c3.l": (P_Q3, "| (l, b) | ([[358.2]] +- 1.7, -3.2 +- 1.9) deg"), "c3.b": (P_Q3, "| (l, b) | (358.2 +- 1.7, [[-3.2]] +- 1.9) deg"),
    "c3.edr3.dr4A": (P_Q3, "EDR3: [[5.83]] +- 0.14 (DR4) against 5.05"), "c3.edr3.A": (P_Q3, "(DR4) against [[5.05]] +- 0.35 microarcsec/yr (EDR3)"),
    "c3.edr3.sA": (P_Q3, "(DR4) against 5.05 +- [[0.35]] microarcsec/yr (EDR3)"), "c3.edr3.diff": (P_Q3, "the difference, [[0.78]], is 2.1 times"),
    "c3.edr3.times": (P_Q3, "the difference, 0.78, is [[2.1]] times the combined uncertainty"),
    "c3.gX": (P_Q3, "| [[+5.82]] +- 0.14 microarcsec/yr; a_X = 8.46"), "c3.s_gX": (P_Q3, "| +5.82 +- [[0.14]] microarcsec/yr; a_X = 8.46"),
    "c3.lmax": (P_Q3, "**Adopted l_max = [[10]]**"),
    "c4.exp": (P_Q4, "**-[[6.98]] +- 0.12 km/s/Myr = 4.80 +- 0.08 uas/yr**"), "c4.s_exp": (P_Q4, "**-6.98 +- [[0.12]] km/s/Myr = 4.80 +- 0.08 uas/yr**"),
    "c4.exp_uas": (P_Q4, "**-6.98 +- 0.12 km/s/Myr = [[4.80]] +- 0.08 uas/yr**"), "c4.s_exp_uas": (P_Q4, "**-6.98 +- 0.12 km/s/Myr = 4.80 +- [[0.08]] uas/yr**"),
    "c4.exp_R0": (P_Q4, "expected centripetal term from R0 = [[8.178]] +- 0.013 (stat)"),
    "c4.sgra": (P_Q4, "the Sgr A* proper motion [[-6.411]] +- 0.008 mas/yr along the plane"), "c4.vsun": (P_Q4, "correction [[12.24]] +- 2 km/s"),
    "c4.k474": (P_Q4, "lane arithmetic: [[4.74047]] x 6.411 x 8.178 - 12.24"), "c4.exp_V": (P_Q4, "x 6.411 x 8.178 - 12.24 = [[236.3]] km/s, and"),
    "c4.nax_lo": (P_Q4, "X component [[-1.3]] % to +2.7 % about 6.98"), "c4.nax_hi": (P_Q4, "X component -1.3 % to [[+2.7]] % about 6.98"),
    "c4.X_lo": (P_Q4, "expected vector from (+[[6.89]], -0.20, -0.20) to"), "c4.Y_a": (P_Q4, "expected vector from (+6.89, [[-0.20]], -0.20) to"),
    "c4.Z_a": (P_Q4, "expected vector from (+6.89, -0.20, [[-0.20]]) to"), "c4.X_hi": (P_Q4, "to (+[[7.17]], -0.48, -0.40)"),
    "c4.Y_b": (P_Q4, "to (+7.17, [[-0.48]], -0.40)"), "c4.Z_b": (P_Q4, "to (+7.17, -0.48, [[-0.40]])"),
    "c4.bar_lo": (P_Q4, "| Galactic bar | about [[0.04]] (most models); 0.09"), "c4.bar_hi": (P_Q4, "| Galactic bar | about 0.04 (most models); [[0.09]] (Perez-Villegas"),
    "c4.spiral": (P_Q4, "| Spiral arms | [[0.10]], syst about"), "c4.lmc_lo": (P_Q4, "| LMC | [[0.18]] to 0.45 for"), "c4.lmc_hi": (P_Q4, "| LMC | 0.18 to [[0.45]] for"),
    "c4.icrf": (P_Q4, "uas/yr, against their [[5.83]] +- 0.23"), "c4.s_icrf": (P_Q4, "uas/yr, against their 5.83 +- [[0.23]]"),
    "c4.mac_lo": (P_Q4, "the VLBI estimates [[5.1]]-6.4 are described"), "c4.mac_hi": (P_Q4, "the VLBI estimates 5.1-[[6.4]] are described"),
    "c4.mac_ind_lo": (P_Q4, "independent estimates of [[4.8]]-5.4 uas/yr from maser"), "c4.mac_ind_hi": (P_Q4, "independent estimates of 4.8-[[5.4]] uas/yr from maser"),
    "c4.bovyV": (P_Q4, "**V0 = [[244]] +- 8 km/s**"), "c4.s_bovyV": (P_Q4, "**V0 = 244 +- [[8]] km/s**"), "c4.bovyR0": (P_Q4, "with R0 = [[8.275]] +- 0.034 kpc: **V0"),
    "c4.tk_iau": (P_Q4, "the expected magnitude is [[3.8]] uas/yr"), "c4.tk_reid": (P_Q4, "V = 254 +- 16 km/s it is [[5.1]] uas/yr"),
    "c4.tk_dg_lo": (P_Q4, "expected range [[4.3]]-5.7 uas/yr"), "c4.tk_dg_hi": (P_Q4, "expected range 4.3-[[5.7]] uas/yr"),
    "c4.tk": (P_Q4, "Titov & Krasna's [[5.2]] +- 0.2 is +8.3 %"), "c4.s_tk": (P_Q4, "Titov & Krasna's 5.2 +- [[0.2]] is +8.3 %"),
    "c4.akh": (P_Q4, "acceleration ([[2.577]] +- 0.051) e-10 m/s^2 | pixelised Galactic"), "c4.s_akh": (P_Q4, "acceleration (2.577 +- [[0.051]]) e-10 m/s^2 | pixelised Galactic"),
    "c4.akhA": (P_Q4, "Akhmetov's pixelised Galactic [[5.595]] +- 0.105 against 4.80"), "c4.s_akhA": (P_Q4, "Akhmetov's pixelised Galactic 5.595 +- [[0.105]] against 4.80"),
    "c4.la_akh_pct": (P_Q4, "5.595 +- 0.105 against 4.80 +- 0.08 is +[[16.6]] %, 6.0 sigma"), "c4.la_akh_z": (P_Q4, "5.595 +- 0.105 against 4.80 +- 0.08 is +16.6 %, [[6.0]] sigma"),
    "c4.edr3_meas": (P_Q4, "from galactic dynamics\" ([[7.33]] +- 0.51 measured)"), "c4.s_edr3_meas": (P_Q4, "from galactic dynamics\" (7.33 +- [[0.51]] measured)"),
    "c4.la_pct": (P_Q4, "0.12 km/s/Myr is **+[[21.2]] %, 6.3 sigma**"), "c4.la_z": (P_Q4, "0.12 km/s/Myr is **+21.2 %, [[6.3]] sigma**"),
    "c4.vc_lo": (P_Q4, "Fedorov et al. 2025 (MNRAS 2026): [[229.63]] +- 0.30"), "c4.vc_hi": (P_Q4, "Feng et al. 2025 (Cepheids): [[236.8]] +- 0.8"),
    "c4.reidT": (P_Q4, "Theta0 = [[236]] +- 7 km/s; Theta0 + V_sun"), "c4.s_reidT": (P_Q4, "Theta0 = 236 +- [[7]] km/s; Theta0 + V_sun"),
    "c4.reidR0": (P_Q4, "| Reid et al. 2019 masers | - | R0 = [[8.15]] +- 0.15 kpc"),
    "c4.uas_si": (P_Q4, "1 microarcsec/yr = [[4.60566]]e-11 m/s^2 = 1.45343 km/s/Myr"), "c4.uas_kmsmyr": (P_Q4, "1 microarcsec/yr = 4.60566e-11 m/s^2 = [[1.45343]] km/s/Myr"),
    "q1.b30": (P_Q1 + "RESULT.md", "**[[2.558]] +- 0.087**"), "q1.s_b30": (P_Q1 + "RESULT.md", "**2.558 +- [[0.087]]**"),
    "q1.n5": (P_Q1 + "RESULT.md", "(5-parameter: [[2,838]] sources, uninformative)"),
    "q1.r1.A": (P_Q1 + "RESULT.md", "| R1 rehearsal (DR3) | A = [[5.31]] +- 0.32 against"), "q1.r1.sA": (P_Q1 + "RESULT.md", "| R1 rehearsal (DR3) | A = 5.31 +- [[0.32]] against"),
    "q1.r1.ref": (P_Q1 + "RESULT.md", "against Klioner+21's [[5.05]] +- 0.35"), "q1.r1.sref": (P_Q1 + "RESULT.md", "against Klioner+21's 5.05 +- [[0.35]]"),
    "q1.clip": (P_Q1 + "FROZEN_CRITERIA.md", "reject X_i > [[4.1]] x median(X)"), "q1.floor_pct": (P_Q1 + "FROZEN_CRITERIA.md", "and the LMC): [[4]] % of the measured g_R"),
    "q1.lmax_base": (P_Q1 + "FROZEN_CRITERIA.md", "**Baseline l_max = [[3]].**"), "q1.rows": (P_Q1 + "qac1_dr4.out", "dr4: [[2827692]] rows read"),
    "rt.g": (P_Q1 + "RED_TEAM.md", "| [[2.081]] +- 0.178 | +28 % | 3.2 sigma | 2.7 sigma |"), "rt.s": (P_Q1 + "RED_TEAM.md", "| 2.081 +- [[0.178]] | +28 % | 3.2 sigma | 2.7 sigma |"),
    "rt.zM": (P_Q1 + "RED_TEAM.md", "| 2.081 +- 0.178 | +28 % | [[3.2]] sigma | 2.7 sigma |"), "rt.zF": (P_Q1 + "RED_TEAM.md", "| 2.081 +- 0.178 | +28 % | 3.2 sigma | [[2.7]] sigma |"),
    "q2.zK": (P_Q2 + "FROZEN_CRITERIA.md", "**z_K = [[2.974]].**"), "q2.powline": (P_Q2 + "FROZEN_CRITERIA.md", "**A comparison with power < [[0.80]] carries no word**"),
    "q2.diffline": (P_Q2 + "FROZEN_CRITERIA.md", "power = Phi([[0.5]]e-10 / sd_mock(D) - z_K)"), "q2.nmock": (P_Q2 + "qac2_run.out", "z calibrated on [[500]] mocks"),
    "mw.vglide": (P_MW + "RESULT.md", "corresponds to V_c = [[259.5]] km/s at 8.178 kpc"), "mw.ngiants": (P_MW + "RESULT.md", "- [[569,754]] disc giants, 21-61,230 per bin"),
    "mw.vy_pm": (P_MW + "DEPARTURES.md", "v_y +-[[3]] km/s, h 16 / 84 %"),
    "old.Vc": ("closure_2026_12_02/DR4MWV1_milky_way_blind_rerun/BLIND_RERUN.md", "V_c(R0) [[229.15]] +- 9.80."),
    "old.sVc": ("closure_2026_12_02/DR4MWV1_milky_way_blind_rerun/BLIND_RERUN.md", "V_c(R0) 229.15 +- [[9.80]]."),
    "mj.j3c": ("closure_2026_12_03/DR4MJ1_milky_way_joint_odds/RESULT.md", "the observed J3 value is **[[2.9]] : 1 (canonical)"),
    "mj.j3a": ("closure_2026_12_03/DR4MJ1_milky_way_joint_odds/RESULT.md", "(canonical) and [[5.6]] : 1 (alt)** for form B"),
    "mj.j4c": ("closure_2026_12_03/DR4MJ1_milky_way_joint_odds/RESULT.md", "turns it to **[[0.039]] : 1 canonical**"),
    "mj.j4a": ("closure_2026_12_03/DR4MJ1_milky_way_joint_odds/RESULT.md", "and **[[1.5]] : 1 alt**"),
    "mr.pct": ("closure_2026_12_04/MWR1_milky_way_rar_from_dr4/mwr1_run.out", "(the glide sits +[[27]] % above V_c^2 / R"),
}


def git(*a):
    return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True)


def blob(ref, rel):
    r = git("show", f"{ref}:{rel}"); return r.stdout if r.returncode == 0 else None


def is_public(c):
    if not re.fullmatch(r"[0-9a-f]{7,40}", c or ""): return False
    return git("cat-file", "-e", c + "^{commit}").returncode == 0 and git("merge-base", "--is-ancestor", c, "origin/main").returncode == 0


def norm(s):
    for lig, rep in (("ﬀ", "ff"), ("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        s = s.replace(lig, rep)
    import unicodedata
    s = s.replace("ˆ", "^")
    s = s.replace("’", "'").replace("‘", "'").replace("±", "+-").replace("“", '"').replace("”", '"')
    return " ".join(s.replace("−", "-").replace("–", "-").split())


def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "GLN1_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    F = json.load(open(os.path.join(HERE, "GLN1_facts.json")))
    pin = F.get("pin", "")
    srcs = sorted(F["sources"])
    J = lambda rel: json.loads(blob(pin, rel).decode("utf-8").replace("NaN", "null"))
    return dict(F=F, fresh=fresh, npages=len(d),
                lean=open(os.path.join(HERE, "GLN1.lean")).read(), mut=open(os.path.join(HERE, "GLN1_MUTATE.lean")).read(),
                c=open(os.path.join(HERE, "compile.txt")).read(), cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(),
                tex=open(os.path.join(HERE, TEX)).read(), body=open(os.path.join(HERE, "GLN1_note_body.tex")).read(),
                p1=norm(d[0].get_text()), pdftext=norm(" ".join(p.get_text() for p in d)), pdftext_raw=" ".join(p.get_text() for p in d),
                meta=json.load(open(os.path.join(HERE, "GLN1.zenodo.json"))), wbm=json.loads(blob("origin/main", WBM)),
                build=open(os.path.join(HERE, "GLN1_build.out")).read(), mani=json.load(open(os.path.join(HERE, "GLN1_archive_manifest.json"))),
                pinblob={k: hashlib.sha256(blob(pin, k) or b"").hexdigest() for k in srcs},
                disk={k: hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() for k in srcs},
                srctext={k: (blob(pin, k) or b"").decode("utf-8") for k in srcs},
                kit_head={fn: blob("HEAD", f"{REL}/{fn}") for fn in KIT_SRC},
                kit_disk={fn: open(os.path.join(HERE, fn), "rb").read() for fn in KIT_SRC if os.path.isfile(os.path.join(HERE, fn))},
                kitfiles={fn: open(os.path.join(HERE, fn), "rb").read() for fn in os.listdir(HERE) if os.path.isfile(os.path.join(HERE, fn)) and fn != ZIP and not fn.endswith(".pdf")},
                readme=open(os.path.join(HERE, "README.md")).read(),
                js={"q1": J(Q1J), "q2": J(Q2J), "mw": J(MWJ)},
                q4=(blob(pin, Q4) or b"").decode("utf-8"), rc2=(blob(pin, RC2) or b"").decode("utf-8"),
                origin=git("rev-parse", "--short=10", "origin/main").stdout.decode().strip(), wbt=(blob(pin, WBT) or b"").decode("utf-8"), rck=(blob(pin, RCK) or b"").decode("utf-8"),
                cmap=json.load(open(os.path.join(HERE, "GLN1_commit_map.json"))),
                zip=open(os.path.join(HERE, ZIP), "rb").read())


def recompute(V):
    """Independent re-implementation of the arithmetic (FROZEN_CRITERIA.md section 4)."""
    D = {}
    hyp = lambda *xs: math.sqrt(sum(x * x for x in xs))
    g = V["q1.g"]; stat, lmx, mag, flo = V["q1.s_stat"], V["q1.s_lmax"], V["q1.s_mag"], V["q1.s_floor"]
    meas = hyp(stat, lmx, mag); D["meas"] = meas
    kk = V["c3.K11"] * 0.1
    D["exp_g"], D["exp_s"], D["col_g"], D["col_s"] = V["c4.exp"] * kk, V["c4.s_exp"] * kk, V["c3.aX"] * kk, V["c3.s_aX"] * kk
    for k in ("8122", "8178", "8275"):
        ex = V[f"mw.{k}.g"]
        D[f"r1.{k}.d"] = g - ex; D[f"r1.{k}.pct"] = (g / ex - 1.0) * 100.0
        D[f"r1.{k}.sM"] = hyp(meas, V[f"mw.{k}.g_stat"], V[f"mw.{k}.g_syst"]); D[f"r1.{k}.zM"] = (g - ex) / D[f"r1.{k}.sM"]
    ex, es, ey = V["mw.8178.g"], V["mw.8178.g_stat"], V["mw.8178.g_syst"]
    rows = {"r1": (g, ex, {"S": hyp(stat, es), "M": hyp(meas, es, ey), "F": hyp(meas, flo, es, ey)}),
            "r2": (g, D["exp_g"], {"M": hyp(meas, D["exp_s"]), "F": hyp(meas, flo, D["exp_s"])}),
            "r3": (V["c3.aX"], V["c4.exp"], {"M": hyp(V["c3.s_aX"], V["c4.s_exp"]),
                                              "F": hyp(V["c3.s_aX"], V["q1.floor_pct"] * V["c3.aX"] / 100.0, V["c4.s_exp"])}),
            "r4": (D["col_g"], ex, {"M": hyp(D["col_s"], es, ey), "F": hyp(D["col_s"], V["q1.floor_pct"] * D["col_g"] / 100.0, es, ey)})}
    zs = []
    for r_, (m_, e_, tr) in rows.items():
        D[f"{r_}.d"] = m_ - e_; D[f"{r_}.pct"] = (m_ / e_ - 1.0) * 100.0
        for t_, s_ in tr.items():
            D[f"{r_}.s{t_}"] = s_; D[f"{r_}.z{t_}"] = (m_ - e_) / s_; zs.append(D[f"{r_}.z{t_}"])
    pcts = sorted(D[f"{r_}.pct"] for r_ in rows)
    D["pct_min"], D["pct_max"] = pcts[0], pcts[-1]
    zs.sort(); D["z_min"], D["z_max"] = zs[0], zs[-1]
    D["colrec"] = D["col_g"] - g; D["colrecA"] = V["c3.A"] - V["q1.A"]
    D["pair.share"] = V["q2.pair.g"] * 100.0 / (g - ex)
    lm = sorted(V[f"q1.lmax.{L}"] for L in range(1, 9))
    D["lmax_lo"], D["lmax_hi"], D["lmax_rng"] = lm[0], lm[-1], lm[-1] - lm[0]
    D["vd1"] = V["mw.vglide"] - V["mw.8178.Vc"]; D["vd2"] = V["mw.vglide"] - V["c4.exp_V"]
    D["vratio"] = (V["mw.vglide"] - V["mw.8178.Vc"]) / V["mw.8178.Vc_syst"]
    og = ex * (V["old.Vc"] / V["mw.8178.Vc"]) ** 2; os_ = og * 2.0 * V["old.sVc"] / V["old.Vc"]
    D["old.g"], D["old.s"], D["old.d"], D["old.pct"] = og, os_, g - og, (g / og - 1.0) * 100.0
    D["old.sM"], D["old.sF"] = hyp(meas, os_), hyp(meas, flo, os_); D["old.zM"], D["old.zF"] = (g - og) / D["old.sM"], (g - og) / D["old.sF"]
    pm = sorted([D[f"{r_}.pct"] for r_ in rows] + [D["old.pct"]]); D["pct_min"], D["pct_max"] = pm[0], pm[-1]
    zz = sorted([D[f"{r_}.z{t_}"] for r_ in rows for t_ in ("M", "F")] + [D["old.zM"], D["old.zF"]]); D["z_min"], D["z_max"] = zz[0], zz[-1]
    D["w_X.rec_lo"], D["w_X.rec_hi"] = (g / (V["c4.X_hi"] * kk) - 1.0) * 100.0, (g / (V["c4.X_lo"] * kk) - 1.0) * 100.0
    D["w_X.col_lo"], D["w_X.col_hi"] = (V["c3.aX"] / V["c4.X_hi"] - 1.0) * 100.0, (V["c3.aX"] / V["c4.X_lo"] - 1.0) * 100.0
    for k_, x_ in (("Ya", "c4.Y_a"), ("Yb", "c4.Y_b"), ("Za", "c4.Z_a"), ("Zb", "c4.Z_b"), ("colY", "c3.aY"), ("colZ", "c3.aZ")):
        D["w_yz." + k_] = V[x_] * kk
    D["w_akh.rec"] = (V["c4.akh"] / ex - 1.0) * 100.0
    D["w_sys.edr3"] = V["c3.edr3.diff"] * V["c4.uas_si"] * 0.1
    D["w_sys.edr3_r2"], D["w_sys.edr3_r1"] = D["w_sys.edr3"] * 100.0 / D["r2.d"], D["w_sys.edr3"] * 100.0 / D["r1.d"]
    D["w_fr.vprint"] = V["c4.k474"] * -V["c4.sgra"] * V["c4.exp_R0"]
    D["w_fr.dframe"] = D["w_fr.vprint"] - V["mw.8178.vy"]; D["w_fr.dpec"] = V["mw.8178.vyd"] - V["c4.vsun"]; D["w_fr.dtot"] = V["c4.exp_V"] - V["mw.8178.Vc"]
    D["lm.d1"] = V["q1.lmax.1"] - V["q1.lmax.3"]
    D["lm.dmax"] = sorted(abs(V[f"q1.lmax.{L}"] - V["q1.lmax.3"]) for L in range(2, 9))[-1]
    D["dr4.share_rec"] = V["q2.pair.g"] * 100.0 / (V["q2.dr4.g"] - ex)
    D["w_dr4.share_print"] = V["q2.pair.g"] * 100.0 / (V["q2.dr4.g"] - D["exp_g"])
    D["w_dr3.pct"] = (V["q2.dr3.g"] / D["exp_g"] - 1.0) * 100.0
    D["w_dr3.z"] = (V["q2.dr3.g"] - D["exp_g"]) / hyp(V["q2.dr3.s"], D["exp_s"])
    return D


def G_of(F):
    V, D = F["values"], F["derived"]
    return lambda k: float(D[k[2:]]) if k.startswith("d.") else float(V[k])


def fmt(expr, F):
    G = G_of(F); RN = {r_[0]: str(j + 1) for j, r_ in enumerate(F["refs"])}
    env = {"v": lambda k, nd=3: f"{G(k):+.{nd}f}", "n": lambda k, nd=3: f"{G(k):.{nd}f}", "i": lambda k: f"{int(round(G(k))):,}",
           "t": lambda k: None, "r": lambda k: None, "ref": lambda k: None,
           "w": lambda k: F["words"][k], "c": lambda k: F["commits"][k], "rn": lambda k: RN[k]}
    return eval(expr, env)


def _tex_plain(t):
    t = t.replace("\\", "\\textbackslash{}").replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_")
    t = t.replace("\u2013", "--").replace("<=", "$\\le$").replace(">=", "$\\ge$").replace("+-", "$\\pm$").replace("^", "\\^{}")
    t = re.sub(r"(?<![\\$])([<>|])", r"$\1$", t)
    t = t.replace("~", "\\textasciitilde{}")
    t = re.sub(r'"([^"]*)"', r"``\1''", t)
    t = t.replace("\u0144", "\\'{n}").replace("\u0161", "\\v{s}")
    return t.replace("\u2020", "$^{\\dagger}$").replace("\u2248", "$\\approx$")


def tex_of(expr, F, nth):
    e_ = expr.strip()
    if e_ == "NTH": return str(nth)
    if e_ == "REFS": return None                                 # checked by A14
    m = re.match(r"(\w+)\((.*)\)$", e_); f, args = m.group(1), eval(f"({m.group(2)},)")
    if f == "t": return _tex_plain(F["text"][args[0]])
    if f == "r": return F["text"][args[0]]
    if f == "w": return _tex_plain(F["words"][args[0]])
    if f == "c": return "\\texttt{" + F["commits"][args[0]] + "}"
    return fmt(e_, F)


SIG_SPECIAL = {"q1.g": ("q1.s_stat", "d.meas"), "q2.pair.g": "q2.pair.sd", "d.col_g": "d.col_s", "d.exp_g": "d.exp_s", "c3.edr3.A": "c3.edr3.sA"}
def sigma_ok(k, s_):
    if s_ is None: return False
    head, _, last = k.rpartition(".")
    cands = {f"{head}.s_{last}", f"{head}.s{last}", k + "_stat", k + "_s", f"{head}.s"}
    sp = SIG_SPECIAL.get(k); sp = sp if isinstance(sp, tuple) else (sp,)
    return s_ in cands or s_ in sp or (k.endswith("_stat") and s_ == k[:-5] + "_syst")


def is_web(k):
    return k.startswith(WEB_PREFIX)


def placement_rules(body):
    bad = []
    for ln, line in enumerate(body.splitlines(), 1):
        ph = [(m.start(), m.group(1), m.group(0)) for m in re.finditer(r"<<\w+\('([^']+)'[^>]*\)>>", line)]
        for idx, (pos, k, p0) in enumerate(ph):
            tail = line[pos + len(p0):pos + len(p0) + 7]
            if tail.startswith(" \\pm <<") or tail.startswith("\\pm <<"):
                s_ = ph[idx + 1][1] if idx + 1 < len(ph) else None
                if not sigma_ok(k, s_): bad.append(f"l{ln}: {k} +- {s_}")
        if any(is_web(k) for _, k, _ in ph) and "PROVISIONAL" not in line:
            bad.append(f"l{ln}: web-derived value without PROVISIONAL on its line")
    return bad


def json_route(F, js):
    """A12: json values re-read by this file's own key map (independent of GLN1_sources.py)."""
    V = F["values"]; M = {}
    q1, q2, mw = js["q1"], js["q2"], js["mw"]["rows"]
    bb = q1["budget"]["base"]
    for k in ("A", "sA", "ra", "dec", "l", "b"):
        M["q1." + k] = bb[k]
    for k, j in (("gphi", "gphi"), ("s_gphi", "s_gphi"), ("az", "az"), ("s_az", "s_az")):
        M["q1." + k] = bb[j] * 1e10
    M["q1.n_kept"], M["q1.n_of"] = bb["n_kept"], bb["n_of"]
    M["q1.s_bright"], M["q1.s_faint"] = q1["budget"]["bright"]["s_gR"] * 1e10, q1["budget"]["faint"]["s_gR"] * 1e10
    M["q1.g"] = q1["score"]["g_R"] * 1e10
    for k in ("s_stat", "s_lmax", "s_mag", "s_floor", "s_total"):
        M["q1." + k] = q1["budget"][k] * 1e10
    M["q1.A"], M["q1.sA"] = q1["budget"]["base"]["A"], q1["budget"]["base"]["sA"]
    for L in range(1, 9):
        M[f"q1.lmax.{L}"] = q1["budget"]["lmax"][str(L)]["gR"] * 1e10
    M["q1.bright"], M["q1.faint"] = q1["budget"]["bright"]["gR"] * 1e10, q1["budget"]["faint"]["gR"] * 1e10
    pq = q2["paired"]
    M["q2.pair.g"], M["q2.pair.sd"], M["q2.pair.z"], M["q2.pair.power"], M["q2.pair.N"] = pq["g"][0], pq["sd"][0], pq["z"], pq["power"], pq["N"]
    M["q2.dr3.s"], M["q2.dr4.s"] = pq["dr3_alone"]["s_gR"] * 1e10, pq["dr4_alone"]["s_gR"] * 1e10
    for L in range(1, 7):
        M[f"q2.pair.lmax.{L}"] = pq["ladder"][str(L)]
    tb = q2["table"]
    M["q2.nsplit"] = len(tb); M["q2.npow"] = len([r_ for r_ in tb if r_["power"] >= 0.8])
    M["q2.zmax"] = sorted(abs(r_["z"]) for r_ in tb)[-1]; M["q2.zmax_pow"] = sorted(abs(r_["z"]) for r_ in tb if r_["power"] >= 0.8)[-1]
    M["q2.largest.z"], M["q2.largest.power"], M["q2.largest.D"] = q2["largest"]["z"], q2["largest"]["power"], q2["largest"]["D"]
    M["q2.path2.D1"], M["q2.path2.D2"] = tb[0]["D"], q2["path2"]["D2"]
    cg = sorted(c_["dgR"] for c_ in q2["contamination"]); M["q2.contam.min"], M["q2.contam.max"] = cg[0], cg[-1]
    M["q2.dr3.g"], M["q2.dr4.g"] = q2["paired"]["dr3_alone"]["gR"] * 1e10, q2["paired"]["dr4_alone"]["gR"] * 1e10
    for j, row in enumerate(q2["table"]):
        M[f"q2.t.{j}.z"], M[f"q2.t.{j}.power"], M[f"q2.t.{j}.D"] = row["z"], row["power"], row["D"]
    for r0 in ("8.122", "8.178", "8.275"):
        k = r0.replace(".", "")
        M[f"mw.{k}.g"], M[f"mw.{k}.g_stat"], M[f"mw.{k}.g_syst"] = mw[r0]["Vc2_over_R0"] * 1e10, mw[r0]["Vc2_over_R0_stat"] * 1e10, mw[r0]["Vc2_over_R0_syst"] * 1e10
        M[f"mw.{k}.Vc"], M[f"mw.{k}.Vc_syst"], M[f"mw.{k}.Vc_stat"] = mw[r0]["Vc"], mw[r0]["syst"], mw[r0]["stat"]
        M[f"mw.{k}.R0"], M[f"mw.{k}.vy"], M[f"mw.{k}.vyd"] = mw[r0]["R0_kpc"], mw[r0]["vy_sun"], mw[r0]["vy_minus_Vc"]
    M["mw.syst.vy"], M["mw.syst.dist"] = mw["8.178"]["syst_halves"]["vy"], mw["8.178"]["syst_halves"]["dist"]
    miss = [k for k, x in M.items() if k not in V or abs(float(x) - float(V[k])) > 1e-12 * max(1.0, abs(float(x)))]
    return M, miss


def text_route(F, blobs):
    """A12, second half: every value read from a markdown or text file against EXPECT (verbatim context at the pin)."""
    V = F["values"]; bad = []
    for k, (rel, ctx) in EXPECT.items():
        lit = re.search(r"\[\[([^\]]+)\]\]", ctx).group(1)
        plain = ctx.replace("[[", "").replace("]]", "")
        if plain not in " ".join(blobs.get(rel, "").split()): bad.append(k + " (context not in file)")
        elif k not in V or float(lit.replace(",", "")) != float(V[k]): bad.append(k + " (value differs)")
    return bad


def fold(x):
    """Accent-blind form for comparing printed names: TeX accents may come out of the PDF as separate marks."""
    import unicodedata
    x = unicodedata.normalize("NFKD", x)
    return "".join(c for c in x if not unicodedata.combining(c) and c not in "´ˇ˘¨˜`")


def q4_status_rows(q4):
    sec = q4[q4.index("## Per-entry status and URLs"):q4.index("## What was not found")]
    return {m.group(1).strip(): (m.group(2).strip(), m.group(3).strip()) for m in re.finditer(r"^\| ([^|]+) \| ([^|]+) \| ([^|]+) \|$", sec, re.M)
            if m.group(1).strip() not in ("Entry",) and not m.group(1).startswith("---")}


def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; V = F["values"]; W = F["words"]
    nth = A["lean"].count("\ntheorem ")
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    fr = A["fresh"]; parts = ("values", "words", "wsrc", "text", "tsrc", "commits", "sources")
    bad = [f"{p}:{k}" for p in parts for k in set(F.get(p, {})) | set(fr.get(p, {})) if F.get(p, {}).get(k) != fr.get(p, {}).get(k)]
    bad += ["refs"] if F.get("refs") != fr.get("refs") else []
    chk("A2 every fact re-read in a fresh process from the sources equals GLN1_facts.json", fr and not bad,
        f"{sum(len(F[p]) for p in parts)} entries; differ {bad[:4]}")
    nc = [k for k in F["sources"] if not (F["sources"][k] == A["pinblob"].get(k) == A["disk"].get(k)) or blob(F["pin"], k) is None]
    pin_ok = is_public(F.get("pin", ""))
    named = set(F["commits"].values()) | set(A["mani"]["cited_not_archived"].values())
    off = sorted(c_ for c_ in named if not is_public(c_))
    kit_bad = [fn for fn in KIT_SRC if A["kit_head"].get(fn) is None or A["kit_head"][fn] != A["kit_disk"].get(fn)]
    chk("A3 sources: facts sha256 = blob at the public pin = disk; pin and every commit named on origin/main; kit sources = HEAD",
        F["sources"] and not nc and pin_ok and not off and not kit_bad,
        f"{len(F['sources'])} files at {F.get('pin')}; not clean {nc[:3]}; commits off the public branch {off[:3]}; kit not at HEAD {kit_bad[:3]}")
    miss = [k for k, wv in W.items() if wv not in A["srctext"].get(F["wsrc"].get(k), "")]
    tmiss = [k for k, tv in F["text"].items() if " ".join(tv.split()) not in " ".join(A["srctext"].get(F["tsrc"].get(k), "").split())
             and k not in ("wbd1.creators", "wbd1.license", "wbd1.related", "doi.first1", "doi.xa1", "q2.powered")]
    tmiss += [] if all(f"{x_} " in A["srctext"].get(F["tsrc"]["q2.powered"], "") for x_ in F["text"]["q2.powered"].split(", ")) else ["q2.powered"]
    chk("A4 every lane word and every quoted text appears verbatim in its file (blob at the pin)", W and not miss and not tmiss,
        f"{len(W)} words, {len(F['text'])} texts; missing {miss[:3]} {tmiss[:3]}")
    D = recompute(V)
    badd = [k for k in set(D) | set(F["derived"]) if k not in D or k not in F["derived"] or abs(D[k] - F["derived"][k]) > 1e-9 * max(1.0, abs(D[k]))]
    chk("A5 every derived value recomputes (independent code)", not badd, f"{len(D)} derived; bad {badd[:4]}")
    pt = A["pdftext"]; badf, absent = [], []
    for expr, needle in F["printed"]:
        if needle is None: continue
        if fmt(expr, F) != needle: badf.append(expr)
        if norm(needle) not in pt: absent.append(needle)
    tabrow = re.search(r"record gR against record V ?2 ?c ?/R0 \(MWD1 error\) ([0-9.+ ()-]+?) none", pt)
    want_row = " ".join(fmt(x, F) for x in ("n('q1.g',3)", "n('mw.8178.g',3)", "v('d.r1.d',3)", "v('d.r1.pct',1)")) + " " + \
        " ".join(f"{fmt(f'n({chr(39)}d.r1.z{t_}{chr(39)},1)', F)} ({fmt(f'n({chr(39)}d.r1.s{t_}{chr(39)},3)', F)})" for t_ in "SMF")
    row_ok = bool(tabrow) and norm(tabrow.group(1)) == norm(want_row)
    chk("A6 printed needles re-format from the facts and appear in the PDF text; Table 1's first row reads in order",
        not badf and not absent and row_ok, f"{len(F['printed'])} needles; off {badf[:3]}; absent {absent[:3]}; row 1 {'in order' if row_ok else 'DIFFERS'}")
    lits = re.findall(r"/- fact ([^ ]+) -/ \(([^ ]+) : ℝ\)", A["lean"])
    bad7 = [k for k, val in lits if k not in V or abs(float(val) - float(V[k])) > 1e-12 * max(1.0, abs(float(V[k])))]
    for kind, key, nd, val in re.findall(r"/- printed (\w) (\S+) (\S+) -/ \(([^ ]+) : ℝ\)", A["lean"]):
        expr = {"n": f"n({key!r},{nd})", "v": f"v({key!r},{nd})"}[kind]
        if fmt(expr, F).lstrip("+") != val: bad7.append(key)
    tie = all(t_.splitlines()[0] == f"sha256 {fn} {hashlib.sha256(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}"
              for t_, fn in ((A["c"], "GLN1.lean"), (A["cm"], "GLN1_MUTATE.lean")))
    tie = tie and hashlib.sha256(A["lean"].encode()).hexdigest() == A["c"].splitlines()[0].split()[-1]
    lines = A["mut"].splitlines()
    starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
    errl = {int(m.group(1)) for m in re.finditer(r"GLN1_MUTATE\.lean:(\d+):\d+: error", A["cm"])}
    hit = sum(any(starts[j] <= e < starts[j + 1] for e in errl) for j in range(len(starts) - 1))
    chk("A7 Lean literals = facts and printed roundings; compile outputs carry the sha256 of the file compiled; certificate compiles (no error, no sorry); mutant fails on every theorem",
        lits and not bad7 and tie and A["c"].strip().endswith("exit 0") and "error" not in A["c"] and "sorry" not in A["c"]
        and not A["cm"].strip().endswith("exit 0") and hit == nth == A["mut"].count("\ntheorem ") and nth > 0,
        f"{len(lits)} fact literals, {nth} theorems, mutant theorems with an error {hit}; tie {tie}; bad {bad7[:4]}")
    p1 = A["p1"]; cut = p1.find("Summary.")
    labels = ["Information only", "not blind", "POST HOC", "Frozen words first: QAC2 " + W["q2.word"], "split word " + W["q2.split"],
              "release-test word " + W["q2.release"], "self-built by this project", "not a Gaia-only number",
              "affected by which reading of the glide holds", "PROVISIONAL", "The record"]
    m8 = [s_ for s_ in labels if s_ not in p1[:cut]] if cut > 0 else ["no Summary on page one"]
    chk("A8 page one: frozen words and status labels before the summary", not m8, f"missing {m8[:4]}")
    strip_words = sorted(set(W.values()) | {norm(x) for x in F["text"].values()} | {norm(f_) for r_ in F["refs"] for f_ in r_[2]} | {norm(r_[3]) for r_ in F["refs"]}, key=len, reverse=True)
    def strip(b):
        b = norm(b)
        for wv in strip_words: b = b.replace(wv, " ")
        return b.lower()
    md = A["meta"]["metadata"]
    blobs = {"note prose (tex)": A["tex"], "pdf": A["pdftext"], "meta": md["title"] + " " + md["description"]}
    hits = [f"{k}:{s_}" for k, b in blobs.items() for s_ in FORBID if re.search(r"\b" + re.escape(s_), strip(b))]
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        zb = {nm: z.read(nm) for nm in z.namelist()}
    homes = [f"zip:{nm}" for nm, b in zb.items() if HOME.search(b)] + [f"kit:{fn}" for fn, b in A["kitfiles"].items() if HOME.search(b)]
    homes += ["pdf"] if HOME.search(A["pdftext"].encode()) else []
    homes += ["meta"] if HOME.search(json.dumps(A["meta"], ensure_ascii=False).encode()) else []
    close_at = pt.find("The record's standard closing line follows")
    resv = [s_ for s_ in RESERVED if pt.count(s_) != 1 or pt.find(s_) < close_at or close_at < 0]
    chk("A9 no forbidden word in the note's own prose, PDF text or metadata (quoted texts and reference fields removed first); no home path, e-mail address or username in kit, PDF, metadata or archive; the record's reserved words appear once each, in the closing line only",
        not hits and not homes and not resv, ", ".join((hits + homes + [f"reserved:{x}" for x in resv])[:5]))
    zman = {nm.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for nm, b in zb.items()}
    mani = A["mani"]; cited = mani["cited_not_archived"]; ctxt = zb.get("GLN1/CITED_NOT_ARCHIVED.txt", b"").decode()
    arch_bad = [r_ for r_ in mani["archived"] if r_ in F["sources"] and mani["archived"][r_] != F["sources"][r_]]
    arch_bad += [r_ for r_ in mani["archived"] if "/" in r_ and not r_.startswith(REL + "/") and r_ not in F["sources"]
                 and hashlib.sha256(blob(F["pin"], r_) or b"").hexdigest() != mani["archived"][r_]]
    arch_bad += [r_ for r_ in mani["archived"] if "_external_data/" in r_ or "/data/" in r_ or "release_2026_12_02" in r_ or "project_apeiron" in r_]
    cite_bad = [r_ for r_, h in cited.items() if f"{r_} @ {h}" not in ctxt or r_ in zman or not is_public(h) or blob(h, r_) is None
                or (r_ in F["sources"] and hashlib.sha256(blob(h, r_)).hexdigest() != F["sources"][r_])]
    leak = [nm for nm, b in zb.items() if OWNER_PAT.search(" ".join(b.decode("utf-8", "replace").split()))]
    hexc = re.compile(rb"(?<![0-9a-fA-F])([0-9a-f]{10})(?![0-9a-fA-F])")
    unmapped = []
    for nm, b in zb.items():
        if nm.endswith(("COMMIT_MAP.txt", "GLN1_commit_map.json")): continue
        for h in set(x.decode() for x in hexc.findall(b)):
            if git("cat-file", "-e", h + "^{commit}").returncode != 0 or is_public(h): continue
            tw = A["cmap"].get(h, {}).get("public")
            if h not in A["cmap"] or (tw is not None and not (is_public(tw) and git("log", "-1", "--format=%s", tw).stdout == git("log", "-1", "--format=%s", h).stdout)):
                unmapped.append(h)
    cmtxt = zb.get("GLN1/COMMIT_MAP.txt", b"").decode()
    unmapped += [h for h, v_ in A["cmap"].items() if f"{h} -> {v_['public'] or 'none'}" not in cmtxt]
    wb = A["wbm"]["metadata"]
    rel_ids = [r_["identifier"] for r_ in md.get("related_identifiers", [])]
    chk("A10 archive = manifest = bytes; no owner words, data paths or out-of-scope folders archived; cited files at public commits whose blob = the file read; metadata a NEW standalone record with WBD1's creators, licence and related identifiers (the earlier DR4 DOIs); every non-public hash inside an archived file mapped to its public twin",
        zman == mani["archived"] and not arch_bad and cited and not cite_bad and not leak
        and md["creators"] == wb["creators"] and md["license"] == wb["license"]
        and rel_ids == [r_["identifier"] for r_ in wb["related_identifiers"]] and {F["text"]["doi.first1"], F["text"]["doi.xa1"]} <= set(rel_ids)
        and "NEW standalone record" in A["meta"]["built_from"]["record"] and md["description"].endswith("Adopts nothing.</p>")
        and not unmapped, f"{len(zman)} archived, {len(cited)} cited; bad archive {arch_bad[:2]}; bad citations {cite_bad[:2]}; owner words {leak[:2]}; commit map {unmapped[:2] or 'complete'}")
    pat, segs = "", re.split(r"<<(.+?)>>", A["body"])
    for j, sg in enumerate(segs):
        if j % 2 == 0: pat += re.escape(sg)
        else:
            tx = tex_of(sg, F, nth); pat += "(.*?)" if tx is None else re.escape(tx)
    refill = re.fullmatch(pat, A["tex"], re.S) is not None
    pr = placement_rules(A["body"])
    chk("A11 placement: the TeX equals the body re-filled by this file's own formatting; every value +- its own sigma; every line with a web-derived value says PROVISIONAL",
        refill and not pr, f"refill {'equal' if refill else 'DIFFERS'}; rule violations {pr[:3]}")
    M, miss12 = json_route(F, A["js"])
    tb12 = text_route(F, A["srctext"])
    uncov = sorted(k for k in V if k not in M and k not in EXPECT)
    chk("A12 second extraction route for every value: json values by this file's own key map; markdown / text values against a hand-written table of verbatim source contexts; no value uncovered",
        not miss12 and not tb12 and not uncov, f"{len(M)} json, {len(EXPECT)} text; differ {miss12[:3]} {tb12[:3]}; uncovered {uncov[:4]}")
    allowed = {re.sub(r"^[+-]", "", nd) for _, nd in F["printed"] + F.get("printed_meta", []) if nd}
    textnums = set(re.findall(r"\d{1,3}(?:,\d{3})+|\d+(?:\.\d+)?", " ".join(F["text"].values()) + " " + " ".join(W.values()) + " "
                              + " ".join(f_ for r_ in F["refs"] for f_ in r_[2]) + " " + " ".join(r_[3] for r_ in F["refs"])))
    ptn = re.sub(r"×\s?10\s?-?\d+", "×10^e", pt)
    decs = set(re.findall(r"(?<![\w.])\d+\.\d+(?![\w])", ptn))
    ints = set(re.findall(r"(?<![\w.,])(\d{1,3}(?:,\d{3})+|\d{3,})(?![\w.,]\d|[\w])", ptn))
    sd = sorted(d_ for d_ in decs if d_ not in allowed and d_ not in TYPED_DEC and d_ not in textnums)
    si = sorted(i_ for i_ in ints if i_ not in allowed and i_ not in TYPED_INT and i_ not in textnums)
    chk("A13 every decimal and every 3+ digit integer in the PDF text is a printed needle, a fact text, or on the typed list",
        not sd and not si, f"{len(decs)} decimals, {len(ints)} integers; stray {sd[:4]} {si[:4]}")
    q4, rc2, bad14 = A["q4"], A["rc2"], []
    rows = q4_status_rows(q4)
    used = set()
    ptq = pt.replace(" ", "")
    cnt = " ".join(rc2[rc2.index("**Field count**"):rc2.index("## B. Numbers")].split())
    same = {int(x) for x in re.findall(r"\[(\d+)\]", cnt[cnt.index("same site):"):])}
    nr = {int(x) for x in re.findall(r"\[(\d+)\]", cnt[cnt.index("NOT READ **"):cnt.index("Of the 116")])}
    secA = rc2[rc2.index("## A. Reference list as printed"):rc2.index("**Field count**")]
    rcrow = {int(m.group(1)): m.group(0) for m in re.finditer(r"^\| (\d+) \| .*$", secA, re.M)}
    def dia(t):
        for a_, b_ in DIAC: t = t.replace(a_, b_)
        return t
    for a_, b_ in DIAC:
        if b_ not in rc2: bad14.append(f"diacritic {b_} not in REFCHECK.md")
    for j, (key, src, fields, label) in enumerate(F["refs"], 1):
        if j in nr: want2 = "second check: read on two pages except the "
        elif j in same: want2 = "second check: read on two pages, both arXiv"
        else: want2 = "second check: read on two pages"
        if not label.startswith(want2) or (j in nr and "(read on one page)" not in label): bad14.append(f"{key}: label is not REFCHECK.md's verdict")
        if j in nr and label[len(want2):].split(" (read on one page)")[0] not in cnt: bad14.append(f"{key}: NOT READ field not as REFCHECK.md counts it")
        if j not in rcrow or any(f_.replace("arXiv ", "") not in rcrow[j] for f_ in fields[1:]): bad14.append(f"{key}: not REFCHECK.md row {j}")
        if src.startswith("PRIOR_ART.md per-entry table: "):
            spec_ = src[len("PRIOR_ART.md per-entry table: "):]
            name, _, arow = spec_.partition(" ; table A row ")
            if name not in rows: bad14.append(f"{key}: not a QAC4 row"); continue
            used.add(name); st, urls = rows[name]
            if not label.endswith("; first look-up: " + st): bad14.append(f"{key}: first label is not QAC4's {st!r}")
            if arow:
                cell = re.search(r"^\| " + arow + r" \| ([^|]+) \|", q4, re.M)
                if not cell or dia(cell.group(1).strip()) != fields[0]: bad14.append(f"{key}: field differs from QAC4 table A row {arow}")
            elif fields[0] != dia(name): bad14.append(f"{key}: field differs from QAC4's entry name")
            for f_ in fields[1:]:
                a_ = f_.replace("arXiv ", "")
                if not re.fullmatch(r"\d{4}\.\d{4,5}", a_) or a_ not in urls: bad14.append(f"{key}: id {f_} not in QAC4's URL cell")
            line_pdf = norm("; ".join(fields) + ". [" + label + "]").replace(" ", "")
            if fold(line_pdf) not in fold(ptq): bad14.append(f"{key}: printed line not in the PDF")
        elif src.startswith("WBD1 TeX reference line"):
            line = fields[0]
            arx = re.search(r"arXiv:(\d{4}\.\d{4,5})", line).group(1)
            rc_line = [l for l in A["rck"].splitlines() if re.match(r"^1[23]\. ", l) and arx in l]
            if line not in A["wbt"].splitlines() or not rc_line or (line + " [" + _tex_plain(label) + "]") not in A["tex"].splitlines():
                bad14.append(f"{key}: not WBD1's printed line, not in WBD1C's REFCHECK.md, or label missing")
        else:
            bad14.append(f"{key}: unknown source")
    unlisted = sorted(set(rows) - used)
    note = "the references were checked twice but must be checked by a person" in pt
    cited_nums = set(re.findall(r"\[(\d+(?:, \d+)*)\]", pt))
    cited_all = {int(x) for grp in cited_nums for x in grp.split(", ")}
    uncited = [r_[0] for j, r_ in enumerate(F["refs"]) if (j + 1) not in cited_all]
    differs = "attributed to the non-axisymmetric" in pt or "may reflect the non-axisymmetric structure" not in pt
    sign = "the Sgr A* proper motion -6.411" not in pt.replace("−", "-")
    chk("A14 references against both look-up files: every QAC4 per-entry row listed with its fields verbatim (diacritics as REFCHECK.md shows them) and QAC4's label; the second-check label is REFCHECK.md's verdict (two pages / two pages, both arXiv / NOT READ fields on one page); each REFCHECK.md row holds the printed ids; WBD1's two Gaia lines verbatim; each printed and cited; the DIFFERS applied; the proper-motion sign kept",
        F["refs"] and not bad14 and not unlisted and not uncited and note and not differs and not sign,
        f"{len(F['refs'])} references; bad {bad14[:3]}; unlisted {unlisted[:3]}; uncited {uncited[:3]}; note {note}; DIFFERS not applied {differs}; sign dropped {sign}")
    chk("A15 4 to 6 pages; metadata title in the PDF text; README banner and metadata say DRAFT, NOT PUBLISHED",
        4 <= A["npages"] <= 6 and norm(md["title"]).replace("-", "") in pt.replace("-", "") and "DRAFT, NOT PUBLISHED" in A["readme"][:400]
        and A["meta"]["built_from"]["status"] == "DRAFT, NOT PUBLISHED", f"pages {A['npages']}")
    q_plain = A["rck"][A["rck"].index("**Acknowledgement text**"):].split("\n> ", 1)[1].split("\n")[0].strip()
    wt = A["wbt"]; w_ack = wt[wt.index("\\section*{Acknowledgements}\n") + len("\\section*{Acknowledgements}\n"):wt.index("\n\n\\section*{References")]
    nows = lambda x: re.sub(r"\s+", "", x)
    ok16 = w_ack in A["tex"] and F["text"]["ack_tex"] == w_ack and F["text"]["ack_plain"] == q_plain and nows(q_plain) in nows(A["pdftext_raw"])
    chk("A16 Gaia acknowledgement: the TeX holds WBD1's printed version verbatim, and the PDF text equals REFCHECK.md's plain version character for character (whitespace aside)", ok16)
    W_ = F["words"]; T_ = F["text"]
    dis = pt.find("Disclosure of interest")
    need = [W_["q1.label.canonical"], W_["q1.label.alt"], T_["mj.disclose"], T_["mj.reason"], T_["mj.depends"], T_["q1.rt.read"],
            "decides between none of the readings", "affected by which reading of the glide holds"]
    miss17 = [x for x in need if norm(x) not in pt[dis:]] if dis > 0 else ["no disclosure section"]
    odds = all(f"{F['values'][k]:{f}}" in pt for k, f in (("mj.j3c", ".1f"), ("mj.j3a", ".1f"), ("mj.j4c", ".3f"), ("mj.j4a", ".1f")))
    chk("A17 disclosure of interest: its own section with QAC1's frozen labels verbatim, QAC1's red-team reading, DR4MJ1's reason, disclosure, odds and statement, the framework's stake and the note's non-decision",
        not miss17 and odds and dis > 0 and dis < pt.find("The measured glide"), f"missing {miss17[:3]}; odds {odds}")
    d_ = A["meta"]["metadata"]["description"]
    bad18 = [x for x in ("no part that carries", "statistical only;", "compares no theory") if x in d_]
    want18 = [F["words"]["q1.label.canonical"], F["text"]["q1.rt.read"], "section 1 discloses the authors' interest",
              f"{F['derived']['pair.share']:.0f} per cent of the first difference", "no treatment contains a large-scale astrometric systematic",
              f"reads {F['words']['q2.word']}: {F['values']['q2.npow']:.0f} of {F['values']['q2.nsplit']:.0f} comparisons had power",
              f"|z| = {F['values']['q2.zmax']:.2f}", f"{F['derived']['z_min']:.1f} to {F['derived']['z_max']:.1f} sigma under two stated error treatments"]
    miss18 = [x for x in want18 if x not in d_]
    chk("A18 metadata description (D2): no pre-review wording (no part that carries / statistical only; / compares no theory); carries the disclosure labels and red-team reading, the M / F sigma range, the 50 per cent shift with the no-systematic clause, and QAC2's NO WORD with 4 of 17",
        not bad18 and not miss18, f"old wording {bad18[:2]}; missing {miss18[:2]}")
    return out


def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {nm}" + (f"  ({m})" if m else "") for nm, ok, m in res]
    npass = sum(ok for _, ok, _ in res)
    return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"


if __name__ == "__main__":
    A = load()
    if "--twin" not in sys.argv:
        lines, ok, last = report(audit(A), "AUDIT")
        txt = "\n".join(["GLN1 deposit audit (DRAFT, NOT PUBLISHED)"] + lines + [last])
        print("compared with the local origin/main " + A["origin"] + " (stdout only, so the committed output does not move when origin does; fetch before the pre-publication run)")
        print(txt)
        open(os.path.join(HERE, "GLN1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
    TW = []
    B = copy.deepcopy(A); B["F"]["values"]["q1.g"] += 0.001; TW.append(("T-a a wrong number (record glide + 0.001 in the facts)", B))
    zM = A["F"]["derived"]["r1.zM"]; good = f"{zM:.1f} ({A['F']['derived']['r1.sM']:.3f})"; wrong = f"{zM + 1:.1f} ({A['F']['derived']['r1.sM']:.3f})"
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace(good, wrong, 1); TW.append((f"T-b a wrong sigma distance in the PDF text ({good} -> {wrong})", B))
    B = copy.deepcopy(A)
    for X in ("body",):
        B[X] = B[X].replace("$g_R = <<n('q1.g')>> \\pm <<n('q1.s_stat')>>$ (statistical)", "$g_R = <<n('q1.g')>> \\pm <<n('q1.s_lmax')>>$ (statistical)", 1)
    TW.append(("T-c a value placed with a wrong sigma (glide +- its fit-degree term, labelled statistical)", B))
    B = copy.deepcopy(A)
    ln = [l for l in B["body"].splitlines() if l.startswith("\\textbf{The Collaboration's fit}")][0]
    B["body"] = B["body"].replace(ln, ln.replace(", PROVISIONAL)", ")").replace(" (PROVISIONAL inputs)", "").replace(" (PROVISIONAL), so", ", so"))
    B["tex"] = re.sub(r"\(QAC3's read of \[(\d+)\], PROVISIONAL\)", r"(QAC3's read of [\1])", B["tex"]).replace(" (PROVISIONAL inputs)", "").replace("(PROVISIONAL), so no", ", so no")
    TW.append(("T-d a missing PROVISIONAL label (the Collaboration's-fit line)", B))
    B = copy.deepcopy(A); k_ = [j for j, r_ in enumerate(A["F"]["refs"]) if r_[0] == "TLG"][0]
    B["F"]["refs"][k_][2][0] = B["F"]["refs"][k_][2][0].replace("A&A 529, A91", "A&A 529, A92"); TW.append(("T-e a reference field that differs from the look-up file (Titov 2011 A91 -> A92)", B))
    B = copy.deepcopy(A); uk = f"{REL}/FROZEN_CRITERIA.md"
    B["F"]["sources"][uk] = hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest()
    B["disk"][uk] = B["F"]["sources"][uk]; TW.append(("T-f an unpinned source (a file that is not on the public pin)", B))
    B = copy.deepcopy(A); B["lean"] = re.sub(r"(/- fact q1\.g -/ \()([^ ]+)", lambda m: m.group(1) + "2.6785", B["lean"], count=1); TW.append(("T-g a Lean literal moved off its fact", B))
    a_, b_ = f"{A['F']['derived']['r1.pct']:+.1f}", f"{A['F']['derived']['r2.pct']:+.1f}"
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace(a_, "@@").replace(b_, a_).replace("@@", b_)
    B["pdftext"] = B["pdftext"].replace(a_, "@@").replace(b_, a_).replace("@@", b_); TW.append((f"T-h two values swapped in the TeX and PDF ({a_} and {b_})", B))
    B = copy.deepcopy(A); B["tex"] += "\nThis confirms the first reading.\n"; TW.append(("T-i a forbidden word in the note's prose", B))
    B = copy.deepcopy(A); B["pdftext"] += " of 12,345 sources at 0.777"; TW.append(("T-j a stray number in the PDF text", B))
    B = copy.deepcopy(A); lh = git("log", "-1", "--format=%h", "--abbrev=10", "--", f"{REL}/FROZEN_CRITERIA.md").stdout.decode().strip()
    for X in (B["F"], B["fresh"]): X["commits"]["QAC1.crit"] = lh
    TW.append((f"T-k a commit not on the public branch (this kit's own local criteria commit)", B))
    B = copy.deepcopy(A); B["pdftext_raw"] = B["pdftext_raw"].replace("Multilateral", "Multilaterel", 1); TW.append(("T-l one character of the Gaia acknowledgement changed in the PDF", B))
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace("Summary.", "Summary. With kappa = 1/2 FITTED,", 1); TW.append(("T-m a reserved word outside the closing line", B))
    B = copy.deepcopy(A); hnu = A["js"]["mw"]["rows"]["8.178"]["syst_halves"]["hnu"]
    for X in (B["F"], B["fresh"]): X["values"]["mw.syst.vy"] = hnu
    TW.append(("T-n the wrong half-range read for the v_y systematic (HNU's, in the facts and the fresh re-read alike)", B))
    B = copy.deepcopy(A)
    for X in (B["F"], B["fresh"]): X["values"]["c3.l"], X["values"]["c3.b"] = 268.5, -32.2
    TW.append(("T-o (alpha, delta) read as (l, b) from QAC3's table (facts and fresh re-read alike)", B))
    B = copy.deepcopy(A); k_ = [j for j, r_ in enumerate(A["F"]["refs"]) if r_[0] == "TL13"][0]
    for X in (B["F"], B["fresh"]): X["refs"][k_][3] = re.sub(r"^second check: [^;]*", "second check: read on two pages", X["refs"][k_][3])
    TW.append(("T-p a reference label that is not REFCHECK.md's verdict (a NOT READ field labelled read on two pages)", B))
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace(norm(A["F"]["words"]["q1.label.canonical"]), "form B LEVEL")
    TW.append(("T-q a disclosure label dropped (QAC1's canonical label replaced in the PDF text)", B))
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace("may reflect the non-axisymmetric structure of the Galactic gravitational potential", "attributed to the non-axisymmetric Galactic potential")
    TW.append(("T-r the reference check's DIFFERS undone ('attributed' restored)", B))
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace("−6.411", "6.411").replace("-6.411", "6.411")
    TW.append(("T-s the minus sign of the Sgr A* proper motion dropped", B))
    B = copy.deepcopy(A); dd = B["meta"]["metadata"]["description"]
    i0 = dd.index("The search for where the excess lives"); i1 = dd.index("The excess has been stated")
    B["meta"]["metadata"]["description"] = dd[:i0] + "Splits of the quasar sample show no part that carries the excess, at low power. " + dd[i1:]
    TW.append(("T-t the pre-review 'Splits ... no part that carries the excess' sentence restored in the metadata", B))
    B = copy.deepcopy(A); dd = B["meta"]["metadata"]["description"]
    i0 = dd.index("The note decides between no theories of gravity"); i1 = dd.index("</b></p>", i0)
    B["meta"]["metadata"]["description"] = dd[:i0] + "The note compares no theory of gravity." + dd[i1:]
    TW.append(("T-u the metadata disclosure dropped (the pre-review banner sentence restored)", B))
    out = ["GLN1 deposit audit twins (DRAFT, NOT PUBLISHED)"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r_[0].split(" ")[0] for r_ in res if not r_[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
    open(os.path.join(HERE, "GLN1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
