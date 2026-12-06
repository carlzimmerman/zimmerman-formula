#!/usr/bin/env python3
"""EQN1 audit (DRAFT, NOT PUBLISHED). Checks every fact of the note against its committed source at the origin pin,
re-computes every number in SI with its own code, checks the macros, the TeX, the PDF text and the Zenodo description
(word rules, required words, numbers), the metadata, the Lean runs, the kit's files (no home paths, e-mail addresses or
web address of the repository) and the archive. Prints the Zenodo description in full.

  nice -n 17 python3 -I -B EQN1_audit.py           -> EQN1_audit.out, last line "AUDIT: PASS (n checks)" or "AUDIT: FAIL"
  nice -n 17 python3 -I -B EQN1_audit.py --twin    -> EQN1_audit_twins.out: planted errors, each must make a check fail

Needs the research record's git history (for A1) and pdftotext. Never publishes anything.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, hashlib, html, importlib.util, json, math, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = "EQN1_one_postulate_and_the_32pi_2026.tex"; PDF = TEX[:-4] + ".pdf"
FORBIDDEN = [r"\bconfirm\w*", r"\bsupport(s|ed|ing)?\b", r"\brules? out\b", r"\bruled out\b", r"\bprove[sdn]?\b", r"\bproof\b",
             r"\bfavou?r\w*", r"\bcloses\b", r"cold dark matter", r"\bCDM-like\b", r"theory is complete", r"\bcomplete theory\b"]
NEGATION = re.compile(r"\b(not|NOT|no|No|never|neither|Neither|nor|none|NONE|without)\b|\bNot\b")
REQUIRED = ["postulate", "FITTED", "UNDECIDED"]
KIT_TEXT = ["EQN1_sources.py", "EQN1_build.py", "EQN1_audit.py", "EQN1_reader.py", "EQN1.lean", "EQN1_MUTATE.lean", TEX,
            "EQN1_facts_macros.tex", "EQN1_zenodo_metadata.json", "README_FOR_READERS.md", "README.md", "EQN1_publish.py",
            "EQN1_publish_refusal_test.py", "compile.txt", "compile_MUTATE.txt", "EQN1_facts.json"]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, path)); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m


def context():
    S = load("eqn1_sources", "EQN1_sources.py"); B = load("eqn1_build", "EQN1_build.py")
    rd = lambda n: open(os.path.join(HERE, n), encoding="utf-8").read() if os.path.exists(os.path.join(HERE, n)) else ""
    pdftext = subprocess.run(["pdftotext", "-layout", os.path.join(HERE, PDF), "-"], capture_output=True, text=True).stdout
    pages = int(re.search(r"Pages:\s+(\d+)", subprocess.run(["pdfinfo", os.path.join(HERE, PDF)], capture_output=True, text=True).stdout).group(1))
    return dict(S=S, B=B, facts=json.load(open(os.path.join(HERE, "EQN1_facts.json"))), macros=rd("EQN1_facts_macros.tex"),
                tex=rd(TEX), pdf=pdftext, pages=pages, meta=json.load(open(os.path.join(HERE, "EQN1_zenodo_metadata.json"))),
                lean=rd("EQN1.lean"), lean_mut=rd("EQN1_MUTATE.lean"), comp=rd("compile.txt"), comp_mut=rd("compile_MUTATE.txt"),
                kit={n: rd(n) for n in KIT_TEXT}, mani=json.load(open(os.path.join(HERE, "EQN1_archive_manifest.json"))),
                reader_out=rd("EQN1_reader.out"))


def plain(desc):
    return html.unescape(re.sub(r"<[^>]+>", " ", desc))


def sentences(text):
    t = " ".join(text.replace("-\n", "").split())
    return re.split(r"(?<=[.!?])\s+", t)


def word_rules(text, label):
    errs = []
    for pat in FORBIDDEN:
        for m in re.finditer(pat, text, re.I):
            errs.append(f"{label}: forbidden {m.group(0)!r}")
    for s in sentences(text):
        if re.search(r"deriv", s, re.I) and not NEGATION.search(s):
            errs.append(f"{label}: 'deriv...' in a sentence with no negation: {s[:120]!r}")
    for w in REQUIRED:
        if w not in text:
            errs.append(f"{label}: required word {w!r} missing")
    return errs


# ---------------------------------------------------------------- checks: each returns a list of error strings
def A1_facts_reread(C):
    """Every read fact re-read at the pin equals EQN1_facts.json (value, source line, pin)."""
    S = C["S"]; F = C["facts"]; errs = []
    if F["pin"] != S.PIN: errs.append("pin differs from EQN1_sources.PIN")
    try:
        R = S.read_facts(S.PIN)
    except BaseException as e:
        return [f"re-read failed: {e}"]
    for k, d in R.items():
        if k not in F["read"]: errs.append(f"{k} missing from facts.json"); continue
        g = F["read"][k]
        if g["value"] != d["value"] or g["source"] != d["source"] or g["pin"] != d["pin"]:
            errs.append(f"{k}: facts.json {g['value']!r} @ {g['source']} differs from source {d['value']!r} @ {d['source']}")
    for k in F["read"]:
        if k not in R: errs.append(f"{k} in facts.json is not a read fact")
    return errs


def A2_si_recompute(C):
    """Independent SI arithmetic from the read constants; the record's a0; the chain identities; the quoted ratios."""
    F = C["facts"]; v = {k: d["value"] for k, d in F["read"].items()}; D = F["derived"]; errs = []
    c, G = v["c"], v["G"]; H0 = v["H0_m_s_Mpc"] / v["Mpc"]
    if not (c == 299792458.0 and abs(G / 6.6743e-11 - 1) < 1e-12 and abs(H0 * 3.0856775814913673e19 - 67.4) < 1e-9):
        errs.append("constants are not c, CODATA G, H0 = 67.4 km/s/Mpc")
    for foot, om, rec in (("can", v["Omega_L"], v["a0_can_record"]), ("alt", v["Omega_alt"], v["a0_alt_record"])):
        rho = om * 3 * H0 * H0 / (8 * math.pi * G); L = c * (G * rho) ** -0.5; a0 = 0.5 * c * (G * rho) ** 0.5
        Lam = 8 * math.pi * G * rho / c / c; ly = 299792458.0 * 365.25 * 86400
        for key, want in ((f"rho_{foot}", rho), (f"L_{foot}", L), (f"a0_{foot}", a0), (f"Lambda_{foot}", Lam), (f"L_{foot}_Gly", L / ly / 1e9)):
            if abs(D[key] / want - 1) > 1e-12: errs.append(f"{key}: facts {D[key]!r} vs audit {want!r}")
        if abs(a0 / rec - 1) > 5e-5: errs.append(f"a0 {foot} {a0:.6e} differs from the record's {rec}")
        if abs(c * c / (2 * L) / a0 - 1) > 1e-12: errs.append("c^2/(2L) != (1/2) c sqrt(G rho)")
        if abs(L * L * Lam / (8 * math.pi) - 1) > 1e-12: errs.append("L^2 != 8 pi / Lambda")
        if abs(32 * math.pi * a0 * a0 / c ** 4 / Lam - 1) > 1e-12: errs.append("Lambda != 32 pi a0^2 / c^4")
        if abs(c * math.sqrt(8 * math.pi * G * rho / 3) / a0 - 2 * math.sqrt(8 * math.pi / 3)) > 1e-9: errs.append("c H / a0 != 2 sqrt(8 pi/3)")
    if round(math.sqrt(5) / 3, 4) != v["kfp1_k3_v"] or abs(D["v_over_c_rel"] - math.sqrt(5) / 3) > 1e-12: errs.append("0.7454 c check")
    if round(2 * math.sqrt(8 * math.pi / 3), 2) != v["hold1_s2"]: errs.append("5.79 check (HOLD1 S2)")
    r = D["a0_alt"] / D["a0_can"]
    if abs(r - 1 / math.sqrt(v["Omega_L"])) > 1e-12 or round(r, 3) != 1.209: errs.append(f"footing ratio {r}")
    if round((10 ** (math.log10(r) / 2) - 1) * 100) != 10: errs.append("half gap is not about 10 %")
    if not (v["cfg493_floor_dex"] < math.log10(r) / 2): errs.append("floor vs half gap statement")
    if round(math.log10(0.5 / v["cfg493_can"]) / v["cfg493_err_dex"], 2) != v["cfg493_sig_can"]: errs.append("CFG493 canonical 0.80 sigma not reproduced")
    if round(math.log10(0.5 / v["cfg493_alt"]) / v["cfg493_err_dex"], 2) != v["cfg493_sig_alt"]: errs.append("CFG493 alt 1.63 sigma not reproduced")
    mk_alt = math.sqrt(8 * math.pi / 3) / (2 * math.pi); mk_can = mk_alt / math.sqrt(v["Omega_L"])
    if abs(D["milgrom_kappa_alt"] - mk_alt) > 1e-12 or abs(D["milgrom_kappa_can"] - mk_can) > 1e-12: errs.append("Milgrom kappa")
    if f"{mk_alt:.3f}" != v["k074"][1] or (round(mk_alt, 3), round(mk_can, 3)) != (0.461, 0.557): errs.append("Milgrom kappa 0.461 / 0.557 vs ledger K074")
    if round(2 * math.sqrt(8 * math.pi / 3), 2) != round(D["dS_radii_2L"], 2): errs.append("2L in de Sitter radii")
    gap = math.log10(r); kern = math.log10(v["cfg493_kernel_kappa"] / v["cfg493_can"])
    if not (gap / 2 < v["cfg493_kernel_lo"] < gap < v["cfg493_kernel_hi"] and gap / 2 < kern): errs.append("kernel shift is not 'comparable to the gap and larger than half of it'")
    if (v["rts1_pass_n"], v["rts1_fail_n"], v["rts1_nd_n"], v["rts1_total"], v["rts1_frozen_pass"], v["rts1_frozen_fail"]) != (10, 5, 1, 16, 9, 6) \
            or v["rts1_pass_n"] + v["rts1_fail_n"] + v["rts1_nd_n"] != v["rts1_total"]: errs.append("RTS1 gate count")
    if v["rts1_fail_list"].count("G") != v["rts1_fail_n"]: errs.append("RTS1 fail list length")
    return errs


def A3_containment(C):
    """Which ranges contain 0.5, as computed, and as the note and description say."""
    v = {k: d["value"] for k, d in C["facts"]["read"].items()}; errs = []
    want = dict(cfg_can=abs(0.5 - v["cfg493_can"]) <= v["cfg493_can_err"], cfg_alt=abs(0.5 - v["cfg493_alt"]) <= v["cfg493_alt_err"],
                kap_can=v["kap1_can_lo"] <= 0.5 <= v["kap1_can_hi"], kap_alt=v["kap1_alt_lo"] <= 0.5 <= v["kap1_alt_hi"])
    want.update(env_can=v["kap1_env_can_lo"] <= 0.5 <= v["kap1_env_can_hi"], env_alt=v["kap1_env_alt_lo"] <= 0.5 <= v["kap1_env_alt_hi"])
    if want != dict(cfg_can=True, cfg_alt=False, kap_can=True, kap_alt=True, env_can=True, env_alt=True): errs.append(f"containment changed: {want}")
    t = " ".join(C["tex"].split())
    if "the alt range $\\pm\\kAltCe$ does \\emph{not} contain $0.5$" not in t: errs.append("TeX: CFG493 alt must say does not contain")
    if "The canonical range at one sigma contains $0.5$" not in t: errs.append("TeX: CFG493 canonical containment")
    if "0.5$ lies \\kCanSigRec\\,$\\sigma$ (canonical) and \\kAltSigRec\\,$\\sigma$ (alt)" not in t: errs.append("TeX: CFG493's own sigmas")
    if "\\envCanLo\\ to \\envCanHi\\ across the stellar-mass envelope, which contains $0.5$" not in t or "across the envelope, both containing $0.5$" not in t: errs.append("TeX: KDR4 envelope containment")
    d = plain(C["meta"]["metadata"]["description"])
    if "0.345 +- 0.078 alt (does not contain 0.5)" not in d or "0.417 +- 0.095 canonical (contains 0.5)" not in d or "both stellar-mass envelopes, contain 0.5" not in d \
            or "0.80 sigma and 1.63 sigma" not in d or v["cfg493_verdict"] not in d:
        errs.append("description containment words")
    return errs


def A4_macros(C):
    """The macros file equals what the build makes from the facts; every macro carries source path:line and origin."""
    B = C["B"]; F = C["facts"]; errs = []
    lines = [l for l in C["macros"].splitlines() if l.startswith("\\newcommand")]
    if len(lines) != len(B.MACROS): errs.append(f"{len(lines)} macro lines, build defines {len(B.MACROS)}")
    for (name, key, fmt), line in zip(B.MACROS, lines):
        v, src, pin = B.macro_value(F, key)
        if not line.startswith(f"\\newcommand{{\\{name}}}{{{fmt(v)}}} % {key} | "): errs.append(f"macro {name} differs from fact {key}")
        if f"origin {F['pin'][:10]}" not in line or not re.search(r"\| [\w/.\-]+:\d+", line.replace("(" , " ")): errs.append(f"macro {name} lacks path:line / origin")
    used = set(re.findall(r"\\([A-Za-z]+)", C["tex"])); defined = {n for n, _, _ in B.MACROS}
    if "authorName" not in used: errs.append("author macro not used")
    return errs


ALLOWED_TEX_NUMS = {"0.5", "1.0", "2001.09729", "1611.02269", "1909.01734", "2603.21302", "1107.5264", "11pt", "2.3cm", "0.45em", "0.4em", "2.2cm", "3.4cm", "5.41"}


def A5_no_typed_numbers(C):
    """No decimal number is typed into the TeX body: each comes from a macro (structural constants and arXiv ids allowed)."""
    body = C["tex"].split("\\begin{document}", 1)[1]
    body = re.sub(r"\\path\{[^}]*\}", "", body)
    errs = [f"typed number {n!r} in TeX" for n in re.findall(r"(?<![\w.])\d+\.\d+(?:cm|pt|em)?", body) if n not in ALLOWED_TEX_NUMS]
    return errs


def A6_pdf(C):
    """PDF text: word rules, required words, 3 to 5 pages, the title keeps 'Postulate', the subtitle line, the key numbers and DOIs rendered."""
    t = C["pdf"]; errs = word_rules(t, "PDF")
    if not 3 <= C["pages"] <= 5: errs.append(f"{C['pages']} pages")
    if "One Postulate for the Galaxy Acceleration Scale" not in t: errs.append("title")
    if "Not a derivation: the one half was first found by" not in t: errs.append("subtitle line")
    D = C["facts"]["derived"]; v = {k: d["value"] for k, d in C["facts"]["read"].items()}
    for s in (f"{D['a0_can']:.4e}".split("e")[0], f"{D['a0_alt']:.4e}".split("e")[0], f"{D['L_can_Gly']:.1f}", f"{D['L_alt_Gly']:.1f}",
              f"{v['cfg493_can']:.3f} ± {v['cfg493_can_err']:.3f}", f"{v['cfg493_alt']:.3f} ± {v['cfg493_alt_err']:.3f}",
              f"{v['kap1_can_lo']}", f"{v['kap1_can_hi']}", f"{v['sparc_can']}", f"{v['sparc_alt']}", "0.0660", "224.2", "185.5",
              "0.7454", "1.209", "10.5281/zenodo.24752747", "10.5281/zenodo.24827962", "10.5281/zenodo.20670670", "never pooled",
              "passes 10 of its 16 gates", "9 PASSES / 6", "No registered prediction has come true", "wide-binary band G2",
              "CONSISTENT BUT NOT DISCRIMINATING", "0.80", "1.63", "0.461", "0.557", "5.79 de Sitter radii", "How It Turns Einstein",
              "has none yet", "addition to general relativity", "not independent of the theory", "This is not a full literature search"):
        if s not in " ".join(t.split()): errs.append(f"PDF lacks {s!r}")
    for s in ("nature has one free constant fewer", "0.87 errors", "1.99 errors", "1909.01734", "2603.21302", "0.68-0.77", "Why the Constant Is",
              "more than the footing gap"):
        if s in " ".join(t.split()): errs.append(f"PDF still carries {s!r}")
    if re.search(r"/U[s]ers/|@[\w-]+\.\w|github\.com", t): errs.append("PDF carries a home path, e-mail or repository address")
    return errs


def A7_metadata(C):
    """Metadata: first sentence, word rules, numbers from facts, creators / types / licence as KHS1, related DOIs."""
    F = C["facts"]; m = C["meta"]["metadata"]; v = {k: d["value"] for k, d in F["read"].items()}; D = F["derived"]
    d = plain(m["description"]); errs = word_rules(d, "description") + word_rules(m["title"] + " postulate FITTED UNDECIDED", "title")
    first = sentences(d)[0]
    if "postulate" not in first or "not a derivation" not in first: errs.append(f"first sentence: {first[:100]!r}")
    if "Postulate" not in m["title"] or "How It Turns Einstein's 8 pi into 32 pi" not in m["title"] or "Why" in m["title"]: errs.append("title")
    for need_s in ("No registered prediction has come true", "only once the postulate has a reason, and it has none yet",
                   "does not follow sqrt(rho_Lambda(z))", "If rho_Lambda is constant", "not independent of the author",
                   "passes 10 of its 16 gates, fails 5", "9 / 6 / 1", "UNDECIDED on both footings", "which FAILS",
                   "this is not a full literature search", "addition to general relativity"):
        if need_s not in d: errs.append(f"description lacks {need_s!r}")
    for bad in ("nature has one free constant fewer", "0.68-0.77", "1909.01734", "2603.21302"):
        if bad in d: errs.append(f"description still carries {bad!r}")
    if m["creators"] != [dict(name=v["khs1_creator"], affiliation=v["khs1_affil"])]: errs.append("creators differ from KHS1")
    if (m["upload_type"], m["publication_type"], m["license"]) != (v["khs1_upload"], v["khs1_pubtype"], v["khs1_license"]): errs.append("types / licence differ from KHS1")
    rel = {r["identifier"] for r in m["related_identifiers"]}
    need = {v["khs1_doi"], v["pas_doi"], v["june_doi"]}
    if not need <= rel: errs.append(f"related identifiers lack {sorted(need - rel)}")
    for doi in set(re.findall(r"10\.5281/zenodo\.\d+", C["pdf"] + d)):
        if doi not in rel: errs.append(f"DOI {doi} printed but not related")
    allowed = {f"{D['a0_can']:.4e}".replace("e-11", "e-11"), f"{D['a0_alt']:.4e}", f"{D['L_can']:.3e}".replace("e+", "e"), f"{D['L_alt']:.3e}".replace("e+", "e"),
               f"{D['L_can_Gly']:.1f}", f"{D['L_alt_Gly']:.1f}", f"{v['cfg493_can']:.3f}", f"{v['cfg493_can_err']:.3f}", f"{v['cfg493_alt']:.3f}",
               f"{v['cfg493_alt_err']:.3f}", f"{v['cfg493_floor_pct']:.1f}", f"{v['kap1_can_best']:.3f}", f"{v['kap1_can_lo']}", f"{v['kap1_can_hi']}",
               f"{v['kap1_alt_best']}", f"{v['kap1_alt_lo']}", f"{v['kap1_alt_hi']:.4f}", f"{v['sparc_can']}", f"{v['sparc_alt']}",
               f"{v['sparc_line']:.4f}", f"{v['kfp1_k3_v']}", f"{D['ratio_alt_can']:.3f}", f"{v['H0_m_s_Mpc'] / 1000:.1f}", f"{v['Omega_L']}",
               f"{v['cfg493_sig_can']:.2f}", f"{v['cfg493_sig_alt']:.2f}", f"{v['cfg493_err_dex']:.3f}", f"{D['dS_radii_2L']:.2f}",
               "0.5", "5.41", "1.0"}
    for n in re.findall(r"(?<![\w.])\d+\.\d+(?:e-?\d+)?", d):
        if n not in allowed and not re.fullmatch(r"10\.5281", n): errs.append(f"description number {n!r} not from a fact")
    if "NEW standalone record" not in C["meta"]["built_from"]["record"]: errs.append("built_from record")
    return errs


def A8_lean(C):
    """EQN1.lean compiles (exit 0, no error, no sorry); EQN1_MUTATE.lean fails on each of its 3 theorems (exit 1)."""
    errs = []
    if "sorry" in C["lean"] or "sorry" in C["lean_mut"]: errs.append("sorry present")
    if not C["comp"].rstrip().endswith("exit 0") or "error" in C["comp"]: errs.append("EQN1.lean does not compile cleanly")
    if not C["comp_mut"].rstrip().endswith("exit 1"): errs.append("EQN1_MUTATE.lean did not fail")
    lines = {int(n) for n in re.findall(r"EQN1_MUTATE\.lean:(\d+):\d+: error", C["comp_mut"])}
    thm = {i + 1 for i, l in enumerate(C["lean_mut"].splitlines()) if l.startswith("theorem")}
    spans = sorted(thm) + [10 ** 6]
    hit = {a for a, b in zip(spans, spans[1:]) if any(a <= n < b for n in lines)}
    if hit != thm or len(thm) != 3: errs.append(f"mutant errors in theorems {sorted(hit)} of {sorted(thm)}")
    for t in ("theorem a0_sq", "theorem chain", "theorem thirty_two_pi", "a0 = c ^ 2 / (2 * L)", "G * ρ * L ^ 2 = c ^ 2",
              "Λ = 8 * Real.pi * G * ρ / c ^ 2", "Λ = 32 * Real.pi * a0 ^ 2 / c ^ 4", "a0 ^ 2 = c ^ 2 * G * ρ / 4"):
        if t not in C["lean"]: errs.append(f"EQN1.lean lacks {t!r}")
    return errs


def A9_kit_hygiene(C):
    """No home path, e-mail address or repository web address in any kit text file."""
    errs = []
    for n, t in C["kit"].items():
        if not t: continue
        if re.search(r"/U[s]ers/|/home/\w", t): errs.append(f"{n}: home path")
        if re.search(r"[\w.+-]+@[\w-]+\.[a-z]{2,}", t): errs.append(f"{n}: e-mail address")
        if re.search(r"(?<!git-lfs\.)github\.com", t): errs.append(f"{n}: repository address")   # the Git LFS spec URL is not the repository
    return errs


def A10_archive(C):
    """Manifest sha256 equals the files on disk; the zip holds exactly the archived files with those bytes."""
    import zipfile
    errs = []; M = C["mani"]
    for n, h in M["archived"].items():
        if hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest() != h: errs.append(f"{n} differs from manifest")
    for n, h in M["deposit"].items():
        if hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest() != h: errs.append(f"{n} (deposit) differs from manifest")
    with zipfile.ZipFile(os.path.join(HERE, "EQN1_archive_2026.zip")) as z:
        names = {i.filename.split("/", 1)[1]: hashlib.sha256(z.read(i)).hexdigest() for i in z.infolist()}
    if names != M["archived"]: errs.append("zip members differ from the manifest")
    return errs


def A11_reader(C):
    """The reader script reproduces the note's a0, L and Lambda (re-run here; output equals EQN1_reader.out)."""
    out = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "EQN1_reader.py")], capture_output=True, text=True).stdout
    errs = [] if out == C["reader_out"] else ["reader output differs from EQN1_reader.out"]
    D = C["facts"]["derived"]
    for s in (f"{D['a0_can']:.4e}", f"{D['a0_alt']:.4e}", f"{D['L_can']:.4e}", f"{D['L_alt']:.4e}", f"{D['Lambda_can']:.4e}"):
        if s not in C["reader_out"]: errs.append(f"reader lacks {s}")
    if len(open(os.path.join(HERE, "EQN1_reader.py")).read().splitlines()) > 40: errs.append("reader longer than 40 lines")
    return errs


CHECKS = [A1_facts_reread, A2_si_recompute, A3_containment, A4_macros, A5_no_typed_numbers, A6_pdf, A7_metadata, A8_lean,
          A9_kit_hygiene, A10_archive, A11_reader]


def run(C):
    return [(f.__name__, f(C)) for f in CHECKS]


def twins(C0):
    """Planted errors; each must make at least the named check fail."""
    def T(name, check, mut):
        C = copy.copy(C0); C["facts"] = copy.deepcopy(C0["facts"]); C["meta"] = copy.deepcopy(C0["meta"]); C["kit"] = dict(C0["kit"])
        C["mani"] = copy.deepcopy(C0["mani"]); mut(C)
        f = dict((g.__name__, g) for g in CHECKS)[check]
        e = f(C); return name, check, bool(e), (e[0] if e else "no error")
    def setr(k, val): return lambda C: C["facts"]["read"][k].__setitem__("value", val)
    def setd(k, f): return lambda C: C["facts"]["derived"].__setitem__(k, f(C["facts"]["derived"][k]))
    def desc(f): return lambda C: C["meta"]["metadata"].__setitem__("description", f(C["meta"]["metadata"]["description"]))
    def pdf(f): return lambda C: C.__setitem__("pdf", f(C["pdf"]))
    def tex(f): return lambda C: C.__setitem__("tex", f(C["tex"]))
    return [
        T("a read fact altered (CFG493 alt 0.345 -> 0.355)", "A1_facts_reread", setr("cfg493_alt", 0.355)),
        T("a fact's source line moved", "A1_facts_reread", lambda C: C["facts"]["read"]["sparc_can"].__setitem__("source", C["facts"]["read"]["sparc_can"]["source"] + "1")),
        T("derived a0 canonical off by 1e-6", "A2_si_recompute", setd("a0_can", lambda x: x * (1 + 1e-6))),
        T("G replaced by 6.674e-11 (old value)", "A2_si_recompute", setr("G", 6.674e-11)),
        T("Omega_Lambda 0.6847 -> 0.69", "A2_si_recompute", setr("Omega_L", 0.69)),
        T("HOLD1's 5.79 read as 5.80", "A2_si_recompute", setr("hold1_s2", 5.80)),
        T("CFG493 alt error widened to 0.2 (would contain 0.5)", "A3_containment", setr("cfg493_alt_err", 0.2)),
        T("the TeX rounds the alt miss into a hit", "A3_containment", tex(lambda t: t.replace("does \\emph{not} contain $0.5$", "contains $0.5$"))),
        T("the description calls the alt range a hit", "A3_containment", desc(lambda d: d.replace("(does not contain 0.5)", "(contains 0.5)"))),
        T("a macro edited by hand", "A4_macros", lambda C: C.__setitem__("macros", C["macros"].replace("{9.3603", "{9.3604", 1))),
        T("a macro loses its source", "A4_macros", lambda C: C.__setitem__("macros", re.sub(r"\| origin [0-9a-f]+", "", C["macros"], count=1))),
        T("a number typed into the TeX", "A5_no_typed_numbers", tex(lambda t: t.replace("\\section{What it predicts}", "\\section{What it predicts} 9.36"))),
        T("PDF says 'confirms'", "A6_pdf", pdf(lambda t: t + "\nThe data confirms it.\n")),
        T("PDF says 'supports'", "A6_pdf", pdf(lambda t: t + "\nThis supports the postulate.\n")),
        T("PDF calls the postulate derived", "A6_pdf", pdf(lambda t: t + "\nThe postulate is derived from the action.\n")),
        T("PDF drops UNDECIDED", "A6_pdf", pdf(lambda t: t.replace("UNDECIDED", "open"))),
        T("PDF says cold dark matter", "A6_pdf", pdf(lambda t: t + "\nthe cold dark matter component\n")),
        T("PDF grows to 6 pages", "A6_pdf", lambda C: C.__setitem__("pages", 6)),
        T("PDF drops the SPARC canonical scatter", "A6_pdf", pdf(lambda t: t.replace("0.0563", "0.056"))),
        T("description first sentence without 'not a derivation'", "A7_metadata", desc(lambda d: d.replace("it is not a derivation, and", "and"))),
        T("description says 'rules out'", "A7_metadata", desc(lambda d: d.replace("</p><p>Files", " This rules out LCDM.</p><p>Files"))),
        T("description says 'favours'", "A7_metadata", desc(lambda d: d.replace("</p><p>Files", " The data favours it.</p><p>Files"))),
        T("description drops FITTED", "A7_metadata", desc(lambda d: d.replace("FITTED", "fitted"))),
        T("description number not from a fact (0.418)", "A7_metadata", desc(lambda d: d.replace("0.417 +-", "0.418 +-"))),
        T("related identifiers lose Premise A Is a Unit", "A7_metadata", lambda C: C["meta"]["metadata"].__setitem__("related_identifiers", [r for r in C["meta"]["metadata"]["related_identifiers"] if r["identifier"] != "10.5281/zenodo.24752747"])),
        T("creators changed", "A7_metadata", lambda C: C["meta"]["metadata"].__setitem__("creators", [dict(name="Someone", affiliation="Briar Creek Tech")])),
        T("licence changed", "A7_metadata", lambda C: C["meta"]["metadata"].__setitem__("license", "cc0-1.0")),
        T("Lean: sorry planted", "A8_lean", lambda C: C.__setitem__("lean", C["lean"] + "\ntheorem x : True := by sorry\n")),
        T("Lean: the mutant compiles", "A8_lean", lambda C: C.__setitem__("comp_mut", "exit 0\n")),
        T("Lean: the mutant fails on only two theorems", "A8_lean", lambda C: C.__setitem__("comp_mut", "\n".join(l for l in C["comp_mut"].splitlines() if ":34:" not in l))),
        T("Lean: the theorem states 16 pi", "A8_lean", lambda C: C.__setitem__("lean", C["lean"].replace("Λ = 32 * Real.pi * a0 ^ 2", "Λ = 16 * Real.pi * a0 ^ 2"))),
        T("a home path in a kit file", "A9_kit_hygiene", lambda C: C["kit"].__setitem__("README_FOR_READERS.md", C["kit"]["README_FOR_READERS.md"] + "/Us" + "ers/someone/x")),
        T("an e-mail address in a kit file", "A9_kit_hygiene", lambda C: C["kit"].__setitem__("EQN1_reader.py", C["kit"]["EQN1_reader.py"] + "# someone" + "@" + "example.org")),
        T("the repository's address in a kit file", "A9_kit_hygiene", lambda C: C["kit"].__setitem__("EQN1_build.py", C["kit"]["EQN1_build.py"] + "# git" + "hub.com/x/y")),
        T("manifest hash of the PDF altered", "A10_archive", lambda C: C["mani"]["deposit"].__setitem__(PDF, "0" * 64)),
        T("manifest lists a file the zip lacks", "A10_archive", lambda C: C["mani"]["archived"].__setitem__("EQN1_build.out", C["mani"]["deposit"][PDF])),
        T("RTS1 count read as 11 passes", "A2_si_recompute", setr("rts1_pass_n", 11.0)),
        T("CFG493's 1.63 sigma read as 1.99", "A2_si_recompute", setr("cfg493_sig_alt", 1.99)),
        T("ledger K074 read as kappa 0.471", "A2_si_recompute", setr("k074", ["Milgrom cH/2pi thermal reading", "0.471"])),
        T("kernel shift read as 0.02 dex (below the half gap)", "A2_si_recompute", setr("cfg493_kernel_lo", 0.02)),
        T("KDR4 envelope alt read 0.51-0.61 (would miss 0.5)", "A3_containment", setr("kap1_env_alt_lo", 0.51)),
        T("the TeX drops CFG493's own sigmas", "A3_containment", tex(lambda t: t.replace("\\kAltSigRec\\,$\\sigma$ (alt)", "1.99 errors (alt)"))),
        T("the description drops CFG493's verdict", "A3_containment", desc(lambda d: d.replace("CONSISTENT BUT NOT DISCRIMINATING on both footings", "consistent"))),
        T("PDF restores 'nature has one free constant fewer'", "A6_pdf", pdf(lambda t: t + "\nso nature has one free constant fewer.\n")),
        T("PDF restores a removed arXiv row", "A6_pdf", pdf(lambda t: t + "\narXiv:2603.21302\n")),
        T("PDF drops 'No registered prediction has come true'", "A6_pdf", pdf(lambda t: t.replace("No registered prediction has come true", "Some predictions held"))),
        T("PDF drops the frozen 9 / 6 count", "A6_pdf", pdf(lambda t: t.replace("9 PASSES / 6", "10 PASSES / 5"))),
        T("description drops the drift condition", "A7_metadata", desc(lambda d: d.replace("If rho_Lambda is constant, a0", "A0"))),
        T("description restores the unconditional constant claim", "A7_metadata", desc(lambda d: d.replace("</p><p>Files", " So nature has one free constant fewer.</p><p>Files"))),
        T("title goes back to 'Why the Constant Is 32 pi'", "A7_metadata", lambda C: C["meta"]["metadata"].__setitem__("title", "One Postulate for the Galaxy Acceleration Scale: a0 = (1/2) c sqrt(G rho_Lambda), and Why the Constant Is 32 pi")),
        T("description drops G2's FAILS", "A7_metadata", desc(lambda d: d.replace("which FAILS", "which is open"))),
        T("reader output edited", "A11_reader", lambda C: C.__setitem__("reader_out", C["reader_out"].replace("9.3603e-11", "9.3604e-11"))),
    ]


def main():
    twin = "--twin" in sys.argv
    C = context()
    if twin:
        rows = twins(C); ok = all(b for _, _, b, _ in rows)
        out = ["EQN1 audit twins (DRAFT, NOT PUBLISHED): each planted error must make its check fail"]
        out += [f"  [{'BITES' if b else 'MISSED'}] {n} -> {c}: {e[:150]}" for n, c, b, e in rows]
        out.append(f"TWINS: {'PASS' if ok else 'FAIL'} ({sum(b for _, _, b, _ in rows)} of {len(rows)} bite)")
        print("\n".join(out)); open(os.path.join(HERE, "EQN1_audit_twins.out"), "w").write("\n".join(out) + "\n")
        sys.exit(0 if ok else 1)
    res = run(C); ok = all(not e for _, e in res)
    out = [f"EQN1 audit (DRAFT, NOT PUBLISHED); facts pinned at origin {C['facts']['pin']}"]
    for name, e in res:
        doc = dict((f.__name__, f.__doc__) for f in CHECKS)[name].strip().splitlines()[0]
        out.append(f"  [{'PASS' if not e else 'FAIL'}] {name}: {doc}")
        out += [f"      {x}" for x in e]
    out.append("Zenodo title: " + C["meta"]["metadata"]["title"])
    out.append("Zenodo description, in full (HTML tags removed):")
    out += ["  " + s for s in sentences(plain(C["meta"]["metadata"]["description"]))]
    out.append(f"AUDIT: {'PASS' if ok else 'FAIL'} ({len(res)} checks)")
    print("\n".join(out)); open(os.path.join(HERE, "EQN1_audit.out"), "w").write("\n".join(out) + "\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
