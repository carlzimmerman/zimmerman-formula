#!/usr/bin/env python3
"""OORT1E deposit kit (DRAFT, NOT FILED), step 2: audit; with --twin, the planted errors that must make it fail.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/OORT1E_audit.py         -> OORT1E_audit.out
  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/OORT1E_audit.py --twin  -> OORT1E_audit_MUTATE.out

Checks (FROZEN_CRITERIA.md section 4):
 A1 build FINAL; A2 facts re-read in a fresh process equal OORT1E_facts.json; A3 each source's sha256: facts = blob at the
 pinned commit; lane files and the August note equal at HEAD too; record-wide files still hold the quoted text at HEAD;
 A4 every lane word verbatim in its lane file; A5 derived values recomputed by this file's own code; A6 printed needles
 re-format from the facts and appear in the PDF text; A7 Lean literals equal facts / printed roundings, certificate
 compiles, mutant fails on every theorem; A8 page one: title, DOI, frozen words of every run, labels; A9 no forbidden word
 in the erratum's own prose, PDF text or metadata (lane words removed first), no home path in the archive; A10 archive =
 manifest, owner-quoting files cited not archived, no external data, KIL1's creators and licence in both metadata files;
 A11 placement (re-fill and rules); A12 second extraction route (json by this file's own key map, md by its own patterns);
 A13 strict numbers in the PDF text; A14 references only from CITATIONS.md (READ ON THE PAGE; PARTLY READ: seen fields) and
 FETCH_LOG.md; A15 the version-2 plan. Revised under D12 (A3 origin pin, A7 hash tie, A9 any-platform home path and username,
 A10 creators per mode, A11 footing tags on text facts, A14 CITATIONS.md).
Twins (each must fail at least one check): a number, a word, a sign, a source hash, a value from the wrong json key, two
values swapped in the TeX, an alt value in a canonical slot, a forbidden word, a stray number, a Lean literal, a version-1
file dropped from the plan, an owner-quoting file archived. Nothing is deposited; Zenodo is never contacted.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = "OORT1E_oort_erratum_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "OORT1E_archive_2026.zip"
KIL1_META = "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json"
FETCH_LOG = "closure_2026_12_03/OORT1_oort_cloud_efe_test/FETCH_LOG.md"
ZREC = "closure_2026_12_02/DR4FRZ_freeze_proof/zenodo_records.json"
KIL1_BODY = "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_note_body.tex"
CITE = "closure_2026_12_04/OORT1EC_citation_lookup/CITATIONS.md"
REFCHK = "closure_2026_12_04/REFCHK1_second_reference_check/REFCHECK.md"
NOTE_META = "opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.zenodo.json"
RECORD_WIDE = ("STANDING.md", "RETRACTIONS.md", ZREC, KIL1_META, KIL1_BODY)
HOMEPAT = (b"/" b"Users/", b"/" b"home/", b"C:" b"\\Users", b"carl" b"zimmerman")      # any platform, and the username (S13)
FT = ("canonical", "alt")
FORBID = ("/" "users/", "cold dark matter", "cdm-like", "confirm", "support", "rules out", "ruled out", "rule out", "closes",
          "closed", "close the", "proves", "proven", "prove ", "favour", "favor", "we adopt", "is adopted here", "particle",
          "dark matter")
# Typed numbers allowed in the PDF text (A13): labels and definitions, not measurements.
TYPED_DEC = {"1.5": "reservoir exponent a^-1.5 (OORT1 criteria; a model input)", "5.41": "FITTED constant (standard line)"}
TYPED_INT = {"8462852": "the name KIC 8462852", "2026": "dates", "2024": "year of [9] in prose", "2016": "year in prose", "2017": "year in prose", "100": "forecast N", "300": "forecast N", "1,000": "forecast N"}
O1 = "closure_2026_12_03/OORT1_oort_cloud_efe_test/"; O4 = "closure_2026_12_03/OORT4_first_observation_selection_test/"
JSON = {"jpl": O1 + "oort1_data_result.json", "a1": O1 + "oort1_data_orig_result.json", "code": O1 + "oort1_data_code_result.json",
        "fwd": O1 + "oort1_fwd_summary.json", "o4": O4 + "oort4_result.json"}
OWNER_PAT = re.compile(r"(?:owner's words:?|owner:|owner typed|owner's typed words in its chat:)\s*(?:>\s*)?\"([^\"]{2,120})\"|\"([Yy]es[ ,][^\"]{0,80})\"")


def git(*a):
    r = subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True); return r.stdout if r.returncode == 0 else None


def sha(b): return hashlib.sha256(b).hexdigest() if b is not None else None


def norm(s):
    for lig, rep in (("ﬀ", "ff"), ("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        s = s.replace(lig, rep)
    return " ".join(s.replace("−", "-").replace("–", "-").replace("’", "'").replace("‘", "'").split())


def flat(b): return " ".join((b.decode("utf-8", errors="replace") if isinstance(b, bytes) else b).split())


def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "OORT1E_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    F = json.load(open(os.path.join(HERE, "OORT1E_facts.json")))
    pin = F["pin"]
    srcs = sorted(F["sources"])
    kitsrc = [k for k in srcs if k.startswith(REL + "/")]
    rd = lambda fn: open(os.path.join(HERE, fn), encoding="utf-8").read()
    return dict(F=F, fresh=fresh, lean=rd("OORT1E.lean"), mut=rd("OORT1E_MUTATE.lean"), c=rd("compile.txt"), cm=rd("compile_MUTATE.txt"),
                tex=rd(TEX), body=rd("OORT1E_note_body.tex"), p1=norm(d[0].get_text()), pdftext=norm(" ".join(p.get_text() for p in d)),
                npages=len(d), metav2=json.load(open(os.path.join(HERE, "OORT1E.zenodo_v2.json"))),
                metasa=json.load(open(os.path.join(HERE, "OORT1E.zenodo_standalone.json"))),
                kil1=json.loads(git("show", f"HEAD:{KIL1_META}") or b"{}"), plan=json.load(open(os.path.join(HERE, "OORT1E_version2_plan.json"))),
                build=rd("OORT1E_build.out"), mani=json.load(open(os.path.join(HERE, "OORT1E_archive_manifest.json"))),
                pinb={k: (open(os.path.join(ROOT, k), "rb").read() if k in kitsrc else git("show", f"{F.get('file_pin', {}).get(k, pin)}:{k}")) for k in srcs},
                refchk=git("show", f"{F.get('file_pin', {}).get(REFCHK, pin)}:{REFCHK}") or b"",
                headb={k: git("show", f"HEAD:{k}") for k in srcs}, kitsrc=kitsrc, cite=git("show", f"{pin}:{CITE}") or b"",
                v1meta=json.loads(git("show", f"{pin}:{NOTE_META}") or b"{}"),
                zrec_head=json.loads(git("show", f"HEAD:{ZREC}") or b"{}"), zip=open(os.path.join(HERE, ZIP), "rb").read(),
                fetchlog=git("show", f"{pin}:{FETCH_LOG}") or b"")


def recompute(V):
    """Independent re-implementation of the derived arithmetic (FROZEN_CRITERIA.md section 3)."""
    import math
    D = {}
    r = V["v1.Bpar"] / V["v1.Bperp"]
    D["v1ratio"], D["v1pow"], D["v1geff"] = r, math.exp(3.0 * math.log(r) / 7.0), math.exp(math.log(V["v1.Bpar"]) / 7.0)
    sig, VV = V["code.sigma"], V["code.V"]
    B = 2.0 * V["code.ctrl.sigma"] + V["code.ctrl.V"]
    t2 = V["o4.O"] / V["o4.E"] - 1.0
    for ft in FT:
        D[f"o1ratio.{ft}"] = V[f"o1.Bpar.{ft}"] / V[f"o1.Bperp.{ft}"]
        D[f"delta.{ft}"] = (V[f"o1.Bpar.{ft}"] ** 2 - V[f"o1.Bperp.{ft}"] ** 2) / V[f"o1.Bpar.{ft}"] ** 2
        D[f"fwd.{ft}.pct"] = V[f"fwd.U.{ft}.frac"] * 100.0
        D[f"code.{ft}.dU"] = VV / sig - V[f"code.U.{ft}"] / sig
        D[f"code.{ft}.dU_VB"] = (VV - B - V[f"code.U.{ft}"]) / sig
        D[f"o4.{ft}.dEb"] = (t2 - V[f"o4.{ft}.Eb"]) / V["o4.sigma"]
        D[f"o4.{ft}.dU"] = (VV - V[f"code.U.{ft}"] - V[f"o4.{ft}.BT"]) / sig
    D["fwd.newton.pct"] = V["fwd.newton.frac"] * 100.0
    D["code.dN"], D["code.dfloor"] = (VV - V["code.VN"]) / sig, (VV - V["code.floor"]) / sig
    D["code.B"], D["code.VmB"], D["code.Vtop"] = B, VV - B, VV
    D["o4.T2"], D["o4.pct"], D["o4.pct_sig"] = t2, -t2 * 100.0, V["o4.sigma"] * 100.0
    D["o4.VmBT"] = VV - V["o4.canonical.BT"]
    D["o4.dfloor"] = (D["o4.VmBT"] - V["code.floor"]) / sig
    T = RECOMPUTE_TEXT[0]
    D["floor_frac"], D["ring_pct"] = 1.0 - V["o1.CMAX"], (1.0 - V["o1.ring_frac"]) * 100.0
    D["lc"] = math.sqrt(2.0 * float(T["o1.barrier"]) / float(T["o1.torque_a"].replace(",", "")))
    for ft in FT:
        D[f"dJ.{ft}"] = V[f"o1.delta.{ft}"] * math.pi
        D[f"dJlc.{ft}"] = D[f"dJ.{ft}"] / D["lc"]
        D[f"qb.{ft}"] = V["o1.Q2.formB"] / V[f"o1.Q2.{ft}"]
        D[f"qb9.{ft}"] = D[f"qb.{ft}"] * 1e9
    D["o3"] = V["code2.N"] - V["code.neither.N"]
    return D


RECOMPUTE_TEXT = [{}]


def G_of(F):
    V, D = F["values"], F["derived"]
    return lambda k: float(D[k[2:]]) if k.startswith("d.") else float(V[k])


def fmt(expr, F):
    G = G_of(F)
    env = {"v": lambda k, nd=3: f"{G(k):+.{nd}f}", "n": lambda k, nd=3: f"{G(k):.{nd}f}", "i": lambda k: f"{int(round(G(k))):,}",
           "e": lambda k, nd=2: f"{G(k):.{nd}e}".split("e")[0],
           "t": lambda k: None, "R": lambda k: None, "u": lambda k: None, "w": lambda k: F["words"][k], "c": lambda k: F["commits"][k]}
    return eval(expr, env)


UNI = (("ł", "{\\l}"), ("ó", "\\'{o}"), ("ń", "\\'{n}"), ("č", "\\v{c}"), ("ý", "\\'{y}"), ("á", "\\'{a}"), ("Ł", "{\\L}"))
def tex_plain(t):
    t = t.replace("\\", "").replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_").replace("H₀", "H$_0$")
    t = t.replace(" x 1e-6", "$\\times10^{-6}$")
    t = re.sub(r"(-?\d+(?:\.\d+)?)e(-?\d+)", lambda m: f"${m.group(1)}\\times10^{{{int(m.group(2))}}}$", t)
    t = t.replace("–", "--")
    for a_, b_ in UNI: t = t.replace(a_, b_)
    return re.sub(r"(?<![\\$])([<>])", r"$\1$", t)


def tex_of(expr, F, nth):
    e = expr.strip()
    if e == "NTH": return str(nth)
    if e == "REFS": return None
    m = re.match(r"(\w+)\('([^']+)'(?:,\s*(\d+))?\)$", e)
    f, k = m.group(1), m.group(2)
    if f in ("t", "R"): return tex_plain(F["text"][k])
    if f == "u": return F["text"][k]
    if f == "c": return "\\texttt{" + F["commits"][k] + "}"
    if f == "e":
        nd = int(m.group(3)) if m.group(3) else 2
        m_, e_ = f"{G_of(F)(k):.{nd}e}".split("e"); return f"{m_}\\times10^{{{int(e_)}}}"
    return fmt(e, F)


SIGMA_OF = {"code.V": "code.sigma", "code.ctrl.V": "code.ctrl.sigma", "d.o4.T2": "o4.sigma", "v1.kappa": "v1.kappa_sig",
            "k.h0": "k.h0_sig", "k.comb": "k.comb_sig"}
ROWS = (("JPL Small-Body", "jpl."), ("J/MNRAS", "a1."), ("CODE v3.4.0", "code."), ("CODE, comets not", "code2."),
        ("Newtonian tide", "tpl.newton."), ("form B", "tpl.formB."), ("the law, unscreened", "tpl.U."), ("slight boost", "tpl.S."))


def footing(k):
    parts = k.split(".")
    return "alt" if "alt" in parts else ("canonical" if "canonical" in parts else None)


def placement_rules(body, known, ftag=None):
    bad = []; ftag = ftag or {}
    allnames = re.findall(r"<<\w+\('([^']+)'", body)
    for ln, line in enumerate(body.splitlines(), 1):
        ph = [(m.start(), m.end(), m.group(2)) for m in re.finditer(r"<<(\w+)\('([^']+)'[^>]*\)>>", line)]
        names = [k for _, _, k in ph]
        for idx, (s0, e0, k) in enumerate(ph):
            if footing(k) == "alt":                      # an alt key needs its canonical twin earlier in the body, if the twin is printed at all
                twin = ".".join("canonical" if p_ == "alt" else p_ for p_ in k.split("."))
                pos = body.find(line) + s0
                if twin in allnames and twin not in re.findall(r"<<\w+\('([^']+)'", body[:pos]): bad.append(f"l{ln}: {k} before its canonical twin")
            kk = k[2:] if k.startswith("d.") else k
            if ftag.get(kk) in ("canonical", "alt") and footing(k) is None and not ("&" in line and line.rstrip().endswith("\\\\")):
                prev_e = ph[idx - 1][1] if idx else 0
                next_s = ph[idx + 1][0] if idx + 1 < len(ph) else len(line)
                if ftag[kk] not in line[prev_e:s0] + line[e0:next_s]:   # a one-footing text fact needs its footing word beside it (S13)
                    bad.append(f"l{ln}: {k} ({ftag[kk]} only) printed without its footing label")
            lab = re.match(r"\$?\s*\((canonical|alt)\)", line[e0:e0 + 14])
            if lab and footing(k) and footing(k) != lab.group(1): bad.append(f"l{ln}: {k} labelled ({lab.group(1)})")
            if idx + 1 < len(ph) and re.fullmatch(r"\s*(\\pm|\$\\pm\$)\s*", line[e0:ph[idx + 1][0]]):
                if SIGMA_OF.get(k) != ph[idx + 1][2]: bad.append(f"l{ln}: {k} +- {ph[idx + 1][2]}")
        if "&" in line and line.rstrip().endswith("\\\\"):
            lab = line.split("&")[0].strip()
            for pfx, need in ROWS:
                if lab.startswith(pfx):
                    bad += [f"l{ln}: row '{lab[:16]}' holds {k}" for k in names if not k.startswith(need)]
    return bad


def json_route(F, js):
    """A12, json: values re-read by this file's own key map (independent of OORT1E_sources.py)."""
    V = F["values"]; M = {}
    M["jpl.N"] = ("jpl", "N"); M["a1.N"] = ("a1", "primary", "N"); M["code.N"] = ("code", "primary", "N"); M["code2.N"] = ("code", "second_not_in_87", "N")
    for ft in FT:
        M[f"jpl.{ft}.power"] = ("jpl", "power_seen3", ft); M[f"a1.{ft}.power"] = ("a1", "primary", "power_seen3", ft)
        M[f"code.{ft}.power"] = ("code", "primary", "footings", ft, "power_seen3"); M[f"code2.{ft}.power"] = ("code", "second_not_in_87", "footings", ft, "power_seen3")
        M[f"code.{ft}.dU"] = ("code", "primary", "footings", ft, "V", "d_unscreened"); M[f"code.{ft}.dN"] = ("code", "primary", "footings", ft, "V", "d_newton_formB")
        M[f"code.U.{ft}"] = ("code", "primary", "predictions", {"canonical": "U_can", "alt": "U_alt"}[ft])
        M[f"fwd.U.{ft}.frac"] = ("fwd", f"fwd_unscreened_{ft}", "frac_inva_negative")
        M[f"o4.{ft}.Eb"] = ("o4", "footings", ft, "E_b"); M[f"o4.{ft}.Ea"] = ("o4", "footings", ft, "E_a"); M[f"o4.{ft}.dEa"] = ("o4", "footings", ft, "d_from_E_a")
        M[f"o4.{ft}.BT"] = ("o4", "section6_information_only", ft, "B_T"); M[f"o4.{ft}.dU_VmBT"] = ("o4", "section6_information_only", ft, "d_unscreened_at_V_minus_B_T")
    for k, path in (("code.V", ("code", "primary", "V")), ("code.sigma", ("code", "primary", "sigma")), ("code.VN", ("code", "primary", "V_newton_formB")),
                    ("code.floor", ("code", "primary", "newton_floor")), ("code.ctrl.N", ("code", "control", "N")), ("code.ctrl.V", ("code", "control", "V_ctrl")),
                    ("code.ctrl.sigma", ("code", "control", "sigma_ctrl")), ("code.B", ("code", "control", "B")), ("code.of87", ("code", "counts", "of the 87 among kept")),
                    ("fwd.newton.frac", ("fwd", "fwd_newton", "frac_inva_negative")), ("o4.O", ("o4", "H2", "O")), ("o4.E", ("o4", "H2", "E")),
                    ("o4.T2", ("o4", "H2", "T")), ("o4.sigma", ("o4", "H2", "sigma")), ("o4.n", ("o4", "H2", "n"))):
        M[k] = path
    miss = []
    for k, path in M.items():
        try:
            x = js[path[0]]
            for p_ in path[1:]: x = x[p_]
            if abs(float(x) - float(V[k])) > 1e-12 * max(1.0, abs(float(V[k]))): miss.append(k)
        except (KeyError, TypeError):
            miss.append(k + "?")
    return M, miss


MD_ROUTE = {  # A12, md / out: this file's own patterns, each reading the number from a different context than the sources script
    "v1.Bpar": ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", r"an effective coupling (\d+(?:\.\d+)?) G along"),
    "v1.Bperp": ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", r"and (\d+(?:\.\d+)?) G across it"),
    "v1.kappa": ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", r"κ = ½ remains fitted, not derived \(measured (\d+(?:\.\d+)?) ±"),
    "v1.rM.canonical": ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", r"\| Sun \| canonical \| ([\d,]+) \|"),
    "v1.rM.alt": ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", r"\| Sun \| alt \| ([\d,]+) \|"),
    "v1.floor_pct": ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", r"\| floor \(2\.14×10⁻⁵\) \| 0\.977 \| \*\*(\d+(?:\.\d+)?)%\*\* \|"),
    "v1.ceil_pct": ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", r"\| ceiling \(1\.77×10⁻⁴\) \| 0\.599 \| \*\*(\d+(?:\.\d+)?)%\*\* \|"),
    "o1.Bpar.canonical": (O1 + "FROZEN_CRITERIA.md", r"reproducing the note's tensor\): canonical B_par (\d+(?:\.\d+)?)"),
    "o1.delta.alt": (O1 + "FROZEN_CRITERIA.md", r"alt B_par [\d.]+, B_perp [\d.]+, delta (\d+(?:\.\d+)?)"),
    "k.h0": ("STANDING.md", r"\*\*0\.551 ± 0\.043:\*\* .{0,90}The H₀-consistent value is (\d+(?:\.\d+)?) ±"),
    "k.comb": ("STANDING.md", r"current combined value is κ = (\d+(?:\.\d+)?) ±"),
    "a2.U.plane30": (O1 + "oort1_a2_forecast.out", r"30 % lost\s+Newton V \+[\d.]+\s+unscreened V \+(\d+(?:\.\d+)?)"),
    "o3d.maxN": ("closure_2026_12_03/OORT3D_comet_selection_design/RESULT.md", r"largest class-N mean \+(\d+(?:\.\d+)?)"),
}


def md_route(F, pinb):
    miss = []
    for k, (rel, pat) in MD_ROUTE.items():
        m = re.search(pat, flat(pinb.get(rel) or git("show", f"{F['pin']}:{rel}") or b""))
        val = next((g for g in (m.groups() if m else ()) if g), None)
        if val is None or abs(float(val.replace(",", "")) - float(F["values"][k])) > 1e-12: miss.append(k)
    return miss


def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; V = F["values"]
    nth = A["lean"].count("\ntheorem ")
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    fr = A["fresh"]; parts = ("values", "words", "wsrc", "text", "commits", "sources")
    bad = [f"{p}:{k}" for p in parts for k in set(F.get(p, {})) | set(fr.get(p, {})) if F.get(p, {}).get(k) != fr.get(p, {}).get(k)]
    bad += ["v1files"] if F.get("v1files") != fr.get("v1files") else []
    chk("A2 every fact re-read in a fresh process from the sources equals OORT1E_facts.json", fr and not bad,
        f"{sum(len(F[p]) for p in parts)} entries; differ {bad[:4]}")
    nc = [k for k in F["sources"] if F["sources"][k] != sha(A["pinb"].get(k))]
    nh = [k for k in F["sources"] if k not in RECORD_WIDE and sha(A["headb"].get(k)) != F["sources"][k]]
    onorigin = subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", F["pin"], "origin/main"]).returncode == 0
    nc += [] if onorigin and not F.get("old_pin_differ") else ["pin not on origin/main or differs from the old pin"]
    offorigin = [c_ for c_ in set(F["commits"].values()) | set(A["mani"]["cited_not_archived"].values())
                 if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", c_, "origin/main"]).returncode != 0]
    nc += [f"commit {c_} not on origin/main" for c_ in offorigin]
    hz = A["zrec_head"].get("records", {}).get("21966646", {})
    rw = [("STANDING.md", "The H₀-consistent value is 0.58 ± 0.18"), ("STANDING.md", "κ = 0.417 ± 0.095"), ("RETRACTIONS.md", F["text"]["k.ret"]),
          ("STANDING.md", "Form B is not a complete relativistic theory."), (KIL1_BODY, F["text"]["def.rule6"]), (KIL1_BODY, F["text"]["def.p9"])]
    nrw = [f"{f}:{s[:20]}" for f, s in rw if s not in flat(A["headb"].get(f) or b"").replace("**", "")]
    nrw += ["KIL1 creators / licence"] if A["kil1"].get("metadata", {}).get("creators") != json.loads(F["text"]["kil1.creators"]) or A["kil1"].get("metadata", {}).get("license") != F["text"]["kil1.license"] else []
    nrw += ["zenodo_records"] if [dict(name=f["key"], md5=f["checksum"].replace("md5:", ""), size=f["size"]) for f in hz.get("files", [])] != F["v1files"] else []
    chk("A3 sources: facts sha256 = blob at the pinned origin/main commit (= the old local pin); lane files equal at HEAD; kit source = disk = HEAD; every commit named is on origin/main; record-wide files still hold the quoted text at HEAD",
        F["sources"] and not nc and not nh and not nrw, f"{len(F['sources'])} files at {F['pin']}; not clean {nc[:3]}; drifted at HEAD {nh[:3]}; record-wide {nrw[:3]}")
    miss = [k for k, wv in F["words"].items() if wv not in flat(A["pinb"].get(F["wsrc"].get(k)) or git("show", f"{F['pin']}:{F['wsrc'].get(k)}") or b"")]
    chk("A4 every lane word appears verbatim in its lane's file", F["words"] and not miss, f"{len(F['words'])} words; missing {miss[:4]}")
    RECOMPUTE_TEXT[0] = F["text"]
    D = recompute(V)
    badd = [k for k in set(D) | set(F["derived"]) if k not in D or k not in F["derived"] or abs(D[k] - F["derived"][k]) > 1e-9 * max(1.0, abs(D[k]))]
    chk("A5 every derived value recomputes (independent code)", not badd, f"{len(D)} derived; bad {badd[:4]}")
    pt = A["pdftext"]; badf, absent = [], []
    for expr, needle in F["printed"]:
        if needle is None: continue
        if fmt(expr, F) != needle: badf.append(expr)
        if norm(needle) not in pt: absent.append(needle)
    chk("A6 printed needles re-format from the facts and appear in the PDF text", not badf and not absent,
        f"{len(F['printed'])} needles; off {badf[:3]}; absent {absent[:3]}")
    lits = re.findall(r"/- fact ([^ ]+) -/ \(([^ ]+) : ℝ\)", A["lean"])
    bad7 = [k for k, val in lits if k not in V or abs(float(val) - float(V[k])) > 1e-12 * max(1.0, abs(float(V[k])))]
    G = G_of(F)
    for key, nd, val in re.findall(r"/- printed (\S+) (\d+) -/ \(([^ ]+) : ℝ\)", A["lean"]):
        if f"{G(key):+.{int(nd)}f}".lstrip("+") != val: bad7.append(key)
    lines = A["mut"].splitlines()
    starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
    errl = {int(m.group(1)) for m in re.finditer(r"OORT1E_MUTATE\.lean:(\d+):\d+: error", A["cm"])}
    hit = sum(any(starts[j] <= e < starts[j + 1] for e in errl) for j in range(len(starts) - 1))
    chk("A7 Lean literals equal facts and printed roundings; compile outputs carry the sha256 of the Lean files compiled; certificate compiles (no error, no sorry); mutant fails on every theorem",
        lits and not bad7 and A["c"].startswith(f"sha256 OORT1E.lean {sha(A['lean'].encode())}\n")
        and A["cm"].startswith(f"sha256 OORT1E_MUTATE.lean {sha(A['mut'].encode())}\n") and A["c"].strip().endswith("exit 0") and "error" not in A["c"] and "sorry" not in A["c"]
        and not A["cm"].strip().endswith("exit 0") and hit == nth == A["mut"].count("\ntheorem ") and nth > 0,
        f"{len(lits)} fact literals, {nth} theorems, mutant theorems with an error {hit}; bad {bad7[:4]}")
    W = F["words"]
    need1 = ["Erratum to", norm(F["text"]["v1.title"]), F["text"]["v1.doi"], F["text"]["v1.conceptdoi"], "Information only", "Not blind",
             "Frozen words first", W["jpl.word.canonical"], W["a1.word.canonical"], W["code.word.canonical"], W["code2.word.canonical"],
             W["o4.word.canonical"], W["o4.word.alt"], W["o3d.word"], "FITTED", "never pooled", "adopts nothing", "No registered Gaia DR4 word changes"]
    m8 = [s_ for s_ in need1 if s_ not in A["p1"]]
    chk("A8 page one: title naming the August note and its DOI, frozen words of every run, information only, not blind, FITTED, never pooled, adopts nothing",
        not m8, f"missing {m8}")
    words = sorted(set(W.values()), key=len, reverse=True)
    def strip(b):
        b = norm(b)
        for wv in words: b = b.replace(wv, " ")
        return b.lower()
    mv, ms = A["metav2"]["metadata"], A["metasa"]["metadata"]
    blobs = {"tex": A["tex"], "pdf": A["pdftext"], "meta v2": mv["title"] + " " + mv["description"] + " " + mv.get("notes", ""),
             "meta standalone": ms["title"] + " " + ms["description"]}
    hits = [f"{k}:{s_}" for k, b in blobs.items() for s_ in FORBID if s_ in strip(b)]
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        zb = {nm: z.read(nm) for nm in z.namelist()}
    hits += [f"zip:{nm}" for nm, b in zb.items() if any(h_ in b for h_ in HOMEPAT)]
    for fn_ in sorted(os.listdir(HERE)):
        pth = os.path.join(HERE, fn_)
        if os.path.isfile(pth) and not fn_.endswith((".pdf", ".zip")) and any(h_ in open(pth, "rb").read() for h_ in HOMEPAT if h_ != HOMEPAT[-1] or fn_ not in ("OORT1E_audit.py", "OORT1E_build.py")):
            hits.append(f"kit:{fn_}")
    hits += [f"{k}:home" for k, b in blobs.items() if any(h_.decode() in b for h_ in HOMEPAT)]
    chk("A9 no forbidden word in the erratum's own prose, PDF text or metadata (lane words removed first); no home path (any platform) or username in the archive, the kit folder, the PDF or the metadata",
        not hits, ", ".join(hits[:5]))
    zman = {nm.split("/", 1)[1]: sha(b) for nm, b in zb.items()}
    mani = A["mani"]; cited = mani["cited_not_archived"]; ctxt = zb.get("OORT1E/CITED_NOT_ARCHIVED.txt", b"").decode()
    allb = {}
    for rel in set(cited) | set(k for k in zman if k != "CITED_NOT_ARCHIVED.txt"):
        allb[rel] = (git("show", f"{F.get('file_pin', {}).get(rel, F['pin'])}:{rel}") if not rel.startswith(REL + "/") else (open(os.path.join(ROOT, rel), "rb").read() if os.path.isfile(os.path.join(ROOT, rel)) else b""))
    laneeq_c = [rel for rel, h in cited.items() if git("show", f"{h}:{rel}") != allb.get(rel)]
    phr = {(a or b).encode() for rel, by in allb.items() for a, b in OWNER_PAT.findall(flat(by or b""))}
    leak = [nm for nm, b in zb.items() if any(p_ in flat(b).encode() for p_ in phr)]
    notcited = [rel for rel, by in allb.items() if rel not in cited and any(p_ in flat(by or b"").encode() for p_ in phr)]
    laneeq = [rel for rel in zman if rel != "CITED_NOT_ARCHIVED.txt" and zman[rel] != sha(allb.get(rel))]
    ext = [rel for rel in zman if rel.startswith("_external_data/")]
    kc, kl = A["kil1"].get("metadata", {}).get("creators"), A["kil1"].get("metadata", {}).get("license")
    chk("A10 archive = manifest and = the files' bytes; owner-quoting files cited at public commits, not archived; no external data; version 2 keeps version 1's creators, standalone carries KIL1's; licence in both",
        zman == mani["archived"] and cited and all(f"{r_} @ {h}" in ctxt and r_ not in zman for r_, h in cited.items()) and not leak and not notcited
        and not laneeq and not ext and kc and mv["creators"] == A["v1meta"].get("metadata", {}).get("creators") and ms["creators"] == kc
        and mv["license"] == kl == ms["license"]
        and not laneeq_c, f"{len(zman)} archived, {len(cited)} cited; owner words in archive {leak[:3]}; uncited {notcited[:3]}; differ {laneeq[:3]}; cited not at its commit {laneeq_c[:3]}")
    pat, segs = "", re.split(r"<<(.+?)>>", A["body"])
    for j, sg in enumerate(segs):
        if j % 2 == 0: pat += re.escape(sg)
        else:
            tx = tex_of(sg, F, nth); pat += "(.*?)" if tx is None else re.escape(tx)
    refill = re.fullmatch(pat, A["tex"], re.S) is not None
    pr = placement_rules(A["body"], set(V) | {"d." + k for k in F["derived"]} | set(W) | set(F["text"]), F.get("ftag", {}))
    chk("A11 placement: TeX equals the body re-filled by this file's own formatting; placement rules on the body hold",
        refill and not pr, f"refill {'equal' if refill else 'DIFFERS'}; rule violations {pr[:3]}")
    js = {k: json.loads(git("show", f"{F['pin']}:{p}") or b"{}") for k, p in JSON.items()}
    M, miss12 = json_route(F, js)
    miss12 += md_route(F, A["pinb"])
    chk("A12 second extraction route: json values by this file's own key map; md / out values by its own patterns", not miss12,
        f"{len(M)} json values, {len(MD_ROUTE)} md values; differ {miss12[:4]}")
    allowed = {re.sub(r"^[+-]", "", nd) for _, nd in F["printed"] + F.get("printed_meta", []) if nd}
    textnums = set(re.findall(r"\d+(?:\.\d+)?", " ".join(F["text"].values()))) | set(re.findall(r"\d{1,3}(?:,\d{3})+", " ".join(F["text"].values())))
    ptx = re.sub(r"×\s?10\s?-?\d+", "×10^e", re.sub(r"10\s?-4", "10^e", pt))
    decs = set(re.findall(r"(?<![\w.])\d+\.\d+(?![\w])", ptx))
    ints = set(re.findall(r"(?<![\w.,])(\d{1,3}(?:,\d{3})+|\d{3,})(?![\w.,]\d|[\w])", ptx))
    sd = sorted(d_ for d_ in decs if d_ not in allowed and d_ not in TYPED_DEC and d_ not in textnums)
    si = sorted(i_ for i_ in ints if i_ not in allowed and i_ not in TYPED_INT and i_ not in textnums)
    chk("A13 every decimal and every 3+ digit integer in the PDF text is a printed needle, a fact text, or on the typed list",
        not sd and not si, f"{len(decs)} decimals, {len(ints)} integers; stray {sd[:4]} {si[:4]}")
    fl = flat(A["fetchlog"]); cit = flat(A["cite"]).replace("`", "")
    bad14 = []
    rcf = flat(A["refchk"])
    kit2 = A["refchk"].decode().split("## Kit 2")[1].split("## Every DIFFERS")[0]
    two = {int(x) for x in re.search(r"fully matched on a second page \*\*\d+\*\* \(([\d, ]+)\)", flat(kit2)).group(1).split(",")}
    dif = int(re.search(r"\*\*with a DIFFERS \d+\*\* \((\d+),", flat(kit2)).group(1))
    rows = {int(m.group(1)): m.group(0) for m in re.finditer(r"^\| (\d+) \|.*$", kit2, re.M)}
    items = [x for x in A["tex"].split("References (PROVISIONAL")[-1].split("\\item ")[1:]]
    for eid, st, fields, num in F.get("references", []):
        item = norm(items[num - 1]) if num - 1 < len(items) else ""
        if eid.startswith("D-"):
            if st != "REFCHECK SECTION D" or "bibliographic record only; content not read" not in item: bad14.append(f"{eid}: label")
            for f_ in fields:
                if re.sub(r"^doi:", "", f_) not in rcf: bad14.append(f"{eid}:{f_[:30]} not in REFCHECK.md")
            continue
        real = F["text"].get(f"cite.{eid}.status")
        if st != real or real not in ("READ ON THE PAGE", "PARTLY READ"): bad14.append(f"{eid}:{st}")
        if real == "PARTLY READ" and eid not in ("A5", "A6", "C3"): bad14.append(f"{eid}:partly")
        if eid == "C3" and len(fields) != 4: bad14.append("C3 fields")
        for f_ in fields:
            core_ = re.sub(r"^(doi:|arXiv:|data retrieved )", "", f_)
            if core_ not in cit and core_ not in fl: bad14.append(f"{eid}:{f_[:30]}")
        first = fields[0].split()[0] if eid in ("A5", "A6") else fields[0].split(",")[0].split()[-1]
        if num not in rows or first not in rows[num]: bad14.append(f"{eid}: REFCHECK row {num} is not this entry")
        want = "read on two pages" if num in two else "read on one page"
        other = "read on one page" if num in two else "read on two pages"
        if want not in item or other in item: bad14.append(f"{eid}: label not '{want}'")
        if (num == dif) != ("author list differs between two records; to be checked at the publisher" in item): bad14.append(f"{eid}: DIFFERS note")
    sec = pt.split("References (PROVISIONAL")[-1] if "References (PROVISIONAL" in pt else ""
    tsec = A["tex"].split("References (PROVISIONAL")[-1]
    nitems = len(re.findall(r"\\item ", tsec))
    for eid, st, fields, num in F.get("references", []):
        if eid not in ("A5", "A6") and norm(fields[2])[:30].lower() not in sec.lower(): bad14.append(f"{eid} title not in PDF")
        if st == "PARTLY READ" and eid in ("A5", "A6") and "partly checked" not in tsec: bad14.append(f"{eid} not labelled partly checked")
    chk("A14 references against both look-ups: fields from CITATIONS.md READ ON THE PAGE (PARTLY READ: seen fields), FETCH_LOG.md or REFCHECK.md section D; labels 'read on two / one page' as REFCHECK.md's kit 2 verdicts; the DIFFERS note; 'bibliographic record only' on section D entries; each title in the PDF",
        F.get("references") and not bad14 and nitems == len(F["references"]), f"{len(F.get('references', []))} references; bad {bad14[:4]}; entries {nitems}")
    pl = A["plan"]; inh = pl.get("inherited_from_version_1", [])
    loc = [f_["name"] for f_ in inh if not os.path.isfile(os.path.join(ROOT, pl["local_copies_of_version_1_files"].get(f_["name"], "")))
           or hashlib.md5(open(os.path.join(ROOT, pl["local_copies_of_version_1_files"][f_["name"]]), "rb").read()).hexdigest() != f_["md5"]]
    ok15 = (inh == F["v1files"] and len(inh) == int(V["v1.nfiles"]) == 4 and not loc and pl.get("deleted") == [] and pl.get("added") == [PDF, ZIP]
            and not ({PDF, ZIP} & {f_["name"] for f_ in inh}) and pl["version_1"]["deposition_id"] == int(V["v1.depid"])
            and pl["version_1"]["conceptdoi"] == F["text"]["v1.conceptdoi"] and mv["title"] == F["text"]["v1.title"] and mv["version"].startswith("v2")
            and str(int(V["v1.depid"])) in A["metav2"]["built_from"]["record"] and "not a new version" in A["metasa"]["built_from"]["record"]
            and any(r_["identifier"] == F["text"]["v1.doi"] for r_ in ms.get("related_identifiers", [])) and F["text"]["v1.title"] in ms["title"]
            and ms["title"].startswith("Erratum to") and 3 <= A["npages"] <= 5)
    chk("A15 version-2 plan: the four version-1 files inherited unchanged (= Zenodo's listing = local copies), new names distinct, none deleted; v2 keeps v1's title; standalone relates to the August DOI; at most 5 pages",
        ok15, f"{len(inh)} inherited; local copies differ {loc}; pages {A['npages']}")
    return out


def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {nm}" + (f"  ({m})" if m else "") for nm, ok, m in res]
    npass = sum(ok for _, ok, _ in res)
    return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"


if __name__ == "__main__":
    A = load()
    if "--twin" not in sys.argv:
        lines, ok, last = report(audit(A), "AUDIT")
        txt = "\n".join(["OORT1E deposit audit (DRAFT, NOT FILED)"] + lines + [last]); print(txt)
        open(os.path.join(HERE, "OORT1E_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
    TW = []
    B = copy.deepcopy(A); B["F"]["values"]["code.ctrl.N"] += 1; TW.append(("T-a one number changed (control N + 1 in the facts)", B))
    B = copy.deepcopy(A); B["F"]["words"]["code.word.canonical"] = "NO POWER"; TW.append(("T-b one word changed (CODE canonical UNDECIDED -> NO POWER)", B))
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace("+1.91σ", "-1.91σ", 1); TW.append(("T-c one sign flipped in the PDF text (+1.91 -> -1.91)", B))
    k0 = sorted(A["F"]["sources"])[0]; B = copy.deepcopy(A); B["F"]["sources"][k0] = "0" * 64; TW.append((f"T-d one source hash changed ({os.path.basename(k0)})", B))
    B = copy.deepcopy(A)
    for X in (B["F"], B["fresh"]): X["values"]["code.U.canonical"] = X["values"]["code.U.alt"]
    TW.append(("T-e a value read from the wrong json key (facts and fresh re-read agree)", B))
    B = copy.deepcopy(A); a_, b_ = "0.091 / 0.102", "0.121 / 0.120"
    B["tex"] = B["tex"].replace(a_, "@@").replace(b_, a_).replace("@@", b_); TW.append(("T-f two values swapped in the TeX (JPL and A1 powers)", B))
    B = copy.deepcopy(A); B["body"] = B["body"].replace("<<v('d.code.canonical.dU',2)>>", "<<v('d.code.alt.dU',2)>>", 1)
    TW.append(("T-g an alt value in a canonical slot of the body", B))
    B = copy.deepcopy(A); B["tex"] += "\nThis confirms the erasure.\n"; TW.append(("T-h a forbidden word in the erratum's prose", B))
    B = copy.deepcopy(A); B["pdftext"] += " of 12,345 comets at 0.777"; TW.append(("T-i a stray number in the PDF text", B))
    B = copy.deepcopy(A); B["lean"] = re.sub(r"(/- fact o4\.O -/ \()([^ ]+)", lambda m: m.group(1) + "66.0", B["lean"], count=1); TW.append(("T-j a Lean literal moved off its fact", B))
    B = copy.deepcopy(A); B["plan"]["inherited_from_version_1"] = B["plan"]["inherited_from_version_1"][1:]; TW.append(("T-k a version-1 file dropped from the version-2 plan", B))
    B = copy.deepcopy(A); buf = io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as zi, zipfile.ZipFile(buf, "w") as zo:
        for nm in zi.namelist(): zo.writestr(nm, zi.read(nm))
        cited0 = sorted(r_ for r_ in A["mani"]["cited_not_archived"] if "AMENDMENT_A2" in r_)[0]
        zo.writestr("OORT1E/" + cited0, git("show", f"{A['F']['pin']}:{cited0}"))
    B["zip"] = buf.getvalue(); TW.append(("T-l an owner-quoting file archived", B))
    B = copy.deepcopy(A); B["lean"] = B["lean"].replace("< 0.0005", "< 0.005", 1); TW.append(("T-m the Lean file edited after compile.txt was written (a bound weakened, literals kept)", B))
    B = copy.deepcopy(A); lab = "the Sun's Newtonian pull (canonical, the lane's figure);"
    B["body"] = B["body"].replace(lab, "the Sun's Newtonian pull;", 1); B["tex"] = B["tex"].replace(lab, "the Sun's Newtonian pull;", 1)
    TW.append(("T-n a canonical-only figure printed without its footing label (body and TeX agree)", B))
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace("13-26, doi:10.1016/0019-1035(86)90060-6; read on one page", "13-26, doi:10.1016/0019-1035(86)90060-6; read on two pages", 1)
    TW.append(("T-o a reference labelled 'read on two pages' that REFCHECK.md did not match twice (the 1986 paper)", B))
    out = ["OORT1E deposit audit twins (DRAFT, NOT FILED)"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r_[0].split(" ")[0] for r_ in res if not r_[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
    open(os.path.join(HERE, "OORT1E_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
