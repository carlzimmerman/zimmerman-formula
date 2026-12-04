#!/usr/bin/env python3
"""WBD1 deposit kit (DRAFT, NOT PUBLISHED), step 2: audit; with --twin, the planted errors that must make it fail.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_audit.py         -> WBD1_audit.out
  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_audit.py --twin  -> WBD1_audit_MUTATE.out

Run after the kit is committed (A3 compares the kit's own source files with HEAD). Checks (FROZEN_CRITERIA.md section 4):
 A1 build FINAL; A2 facts re-read in a fresh process equal WBD1_facts.json; A3 sources: facts sha256 = blob at PIN = disk,
 PIN on origin/main, every commit named (note, manifest) resolves and is an ancestor of origin/main, kit sources = HEAD;
 A4 lane words verbatim in their files (blob at PIN); A5 derived values recomputed by this file's own code; A6 printed
 needles re-format from the facts and appear in the PDF text; A7 Lean literals = facts and printed roundings, compile outputs
 carry the sha256 of the file compiled, certificate compiles, mutant fails on every theorem; A8 page one: frozen words before
 the summary, and the status labels; A9 no forbidden word in the note's own prose / PDF / metadata, no home path, e-mail
 address or username in the kit, PDF, metadata or archive; A10 archive = manifest = bytes, cited files at public commits,
 no owner words archived, metadata standalone with KIL1's creators and licence and both earlier DOIs; A11 placement
 (refill equality; footing and sigma rules); A12 second extraction route (json values by this file's own key map); A13
 strict number check; A14 references and prior-art statements against PRIOR_ART.md; A15 pages, title, DRAFT labels.
Twins (each must fail at least one check): a number, a word, a sign, a source hash, a value from a wrong json key, two
values swapped in the TeX, a footing label swapped, a forbidden word, a stray number, a reference field the look-up did not
see, a Lean literal, a commit not on the public branch. Nothing is deposited; Zenodo is never contacted; no token is read.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)
PDF = "WBD1_wide_binary_distance_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "WBD1_archive_2026.zip"
KIL1M = "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1.zenodo.json"
WBP = "closure_2026_12_04/DR4WBP1_wide_binary_distance_prior_art/PRIOR_ART.md"
FA2J = "closure_2026_12_04/DR4FA2_near_far_difference_replication/fa2_results.json"
TD1J = "closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/td1_results.json"
TD1T = "closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/td1_twins.json"
FA1W = "closure_2026_12_04/DR4FA1_faintness_or_acceleration/fa1_words.json"
FA1R = "closure_2026_12_04/DR4FA1_faintness_or_acceleration/fa1_results.json"
TD2J = "closure_2026_12_04/DR4TD2_matched_distance_profile/td2_results.json"
TD2T = "closure_2026_12_04/DR4TD2_matched_distance_profile/td2_twins.json"
FA2T = "closure_2026_12_04/DR4FA2_near_far_difference_replication/fa2_twins.out"
RCK = "closure_2026_12_04/WBD1C_reference_check/REFCHECK.md"
KIT_SRC = ("REVIEW_INDEPENDENT.md", "REVIEW_RESPONSE.md", "FROZEN_CRITERIA.md", "WBD1_sources.py", "WBD1_note_body.tex", "WBD1_build.py", "WBD1_audit.py", "WBD1_publish.py",
           "WBD1_publish_refusal_test.py", "README.md", "DEPARTURES.md")
FT = ("canonical", "alt")
POOLS = ("wide", "close", "rise")
FORBID = ("cold dark matter", "cdm-like", "confirm", "support", "rules out", "ruled out", "rule out", "closes", "closed the",
          "proves", "proven", "prove ", "favour", "favor", "we adopt", "is adopted here")
# Typed numbers allowed in the PDF text (A13): labels and definitions, not measurements; each with its reason.
TYPED_DEC = {"0.3": "close-pool inner edge, kAU (definition)", "0.4": "step-contrast weight (formula)", "1.20": "E4's error factor (check label)",
             "5.41": "FITTED constant", "1.4": "escape-like velocity cut in Chae et al. 2026 (as the look-up records)"}
TYPED_INT = {"100": "slice edge, pc", "150": "slice edge, pc", "200": "slice edge, pc", "250": "slice / sample edge, pc",
             "300": "slice edge, pc", "350": "slice edge, pc", "400": "slice edge, pc", "450": "slice edge, pc",
             "500": "slice / sample edge, pc", "130": "distance limit in print (look-up)", "1000": "1 kAU = 1000 au",
             "2026": "the date and reference years", "2025": "reference year", "2024": "reference year", "2023": "reference year",
             "2022": "reference year", "2020": "reference year"}
_USER = re.escape(os.path.basename(os.path.expanduser("~"))).encode()      # the account name, never typed into a file
HOME = re.compile(rb"/Use" rb"rs/|/ho" rb"me/[a-z]|[A-Za-z]:\\\\Use" rb"rs|" + _USER + rb"|[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[a-z]{2,}")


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
    s = s.replace("’", "'").replace("‘", "'").replace("±", "+-")
    return " ".join(s.replace("−", "-").replace("–", "-").split())


def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "WBD1_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    F = json.load(open(os.path.join(HERE, "WBD1_facts.json")))
    pin = F.get("pin", "")
    srcs = sorted(F["sources"])
    J = lambda rel: json.loads(blob(pin, rel).decode("utf-8").replace("NaN", "null"))
    return dict(F=F, fresh=fresh, npages=len(d),
                lean=open(os.path.join(HERE, "WBD1.lean")).read(), mut=open(os.path.join(HERE, "WBD1_MUTATE.lean")).read(),
                c=open(os.path.join(HERE, "compile.txt")).read(), cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(),
                tex=open(os.path.join(HERE, TEX)).read(), body=open(os.path.join(HERE, "WBD1_note_body.tex")).read(),
                p1=norm(d[0].get_text()), pdftext=norm(" ".join(p.get_text() for p in d)), pdftext_raw=" ".join(p.get_text() for p in d),
                meta=json.load(open(os.path.join(HERE, "WBD1.zenodo.json"))), kil1=json.loads(blob("origin/main", KIL1M)),
                build=open(os.path.join(HERE, "WBD1_build.out")).read(), mani=json.load(open(os.path.join(HERE, "WBD1_archive_manifest.json"))),
                pinblob={k: hashlib.sha256(blob(pin, k) or b"").hexdigest() for k in srcs},
                disk={k: hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() for k in srcs},
                srctext={k: (blob(pin, k) or b"").decode("utf-8") for k in srcs},
                kit_head={fn: blob("HEAD", f"{REL}/{fn}") for fn in KIT_SRC},
                kit_disk={fn: open(os.path.join(HERE, fn), "rb").read() for fn in KIT_SRC if os.path.isfile(os.path.join(HERE, fn))},
                kitfiles={fn: open(os.path.join(HERE, fn), "rb").read() for fn in os.listdir(HERE) if os.path.isfile(os.path.join(HERE, fn)) and fn != ZIP and not fn.endswith(".pdf")},
                readme=open(os.path.join(HERE, "README.md")).read(),
                js={"fa2": J(FA2J), "td1": J(TD1J), "td1t": J(TD1T), "fa1w": J(FA1W), "fa1r": J(FA1R), "td2": J(TD2J), "td2t": J(TD2T)},
                fa2t=(blob(pin, FA2T) or b"").decode("utf-8"), rck=(blob(pin, RCK) or b"").decode("utf-8"),
                cmap=json.load(open(os.path.join(HERE, "WBD1_commit_map.json"))),
                wbp=(blob(pin, WBP) or b"").decode("utf-8"),
                zip=open(os.path.join(HERE, ZIP), "rb").read())


def recompute(V, W):
    """Independent re-implementation of the derived arithmetic (FROZEN_CRITERIA.md section 3)."""
    D = {}
    base = V["fa2.D1"]
    for k in ("E1a", "E1b", "E2b", "E4", "E5", "E6", "Z1", "Z2", "Z3", "Z4", "Z5", "Z6", "Z7", "E2a", "E3", "E7", "ZS"):
        D["chg." + k] = (V["fa2." + k] / base - 1.0) * 100.0
    D["q4pct"] = (V["fa2.Dapp"] / V["fa2.Dabs"] - 1.0) * 100.0
    D["q4keep"] = V["fa2.Dapp"] * 100.0 / V["fa2.Dabs"]
    D["q4.U"], D["q4.V"] = V["fa2.q4.fracU"] * 100.0, V["fa2.q4.fracV"] * 100.0
    D["z1shift"] = abs(V["pz.c1"]) / 1000.0
    D["cross_ratio"] = V["fa2.cross"] * 1000.0 / abs(V["pz.c1"])
    for k in ("d01", "d12", "d23", "d03", "C"):
        z = V[f"fa2.{k}"] / V[f"fa2.{k}_sig"]; D["z." + k] = z
        f = V[f"fa2.widen.{k}"]; D["wz." + k] = z / f if f > 1.0 else z
    D["Ccheck"] = V["fa2.d12"] - 0.4 * V["fa2.d01"] - 0.4 * V["fa2.d23"]
    D["sp.diff"] = V["td1.sp.second"] - V["td1.sp.main"]
    D["sp.tol"] = V["td1.tol.a"] + abs(V["td1.sp.main"]) * V["td1.tol.b"]
    D["f_pct"], D["sf_pct"], D["Fhi_pct"] = V["td1.C.f"] * 100.0, V["td1.C.sf"] * 100.0, V["td1.F_hi.f"] * 100.0
    for ab in ("NV", "NR", "DF"):
        D["abl." + ab] = (1.0 - V[f"td1.{ab}.Dm"] / V["td1.C.Dm"]) * 100.0
    D["compfrac"] = V["td1.diag.8.pair"] / V["td1.diag.0.pair"]
    for p_ in POOLS:
        for j in range(9):
            D[f"rz.{p_}.{j}"] = V[f"td1.res.{p_}.{j}"] / V[f"td1.res.{p_}.{j}_sig"]
    D["patBLc"], D["patBLa"] = V["td1.pow.BLc.PAT"] * 100.0, V["td1.pow.BLa.PAT"] * 100.0
    D["faBL"] = max(V["td1.pow.BLc.FAC"], V["td1.pow.BLc.FAN"], V["td1.pow.BLa.FAC"], V["td1.pow.BLa.FAN"]) * 100.0
    keys = [k for k in W if re.match(r"td1\.q3\.(wide|close|rise)\.(L1|L2|D|D2)\.w\.", k)]
    D["q3.nforms"] = float(len({k.rsplit(".w.", 1)[0] for k in keys}))
    D["q3.tp6_ns"] = float(sum(1 for k in keys if ".w.TP6" in k and W[k] == "NOT SEPARABLE (no power)"))
    D["q3.close_ns"] = float(sum(1 for k in keys if ".close." in k and W[k] == "NOT SEPARABLE (no power)"))
    import math
    for pop in ("C", "HI", "LO", "F_hi"):
        zs, num, den = [], 0.0, 0.0
        for j in range(9):
            r_ = V[f"td1.data.wide.{j}"] - V[f"td1.pop.{pop}.wide.{j}"]
            s2 = V[f"td1.data.wide.{j}_sig"] ** 2 + V[f"td1.pop.{pop}.wide.{j}_sem"] ** 2
            zs.append(r_ / math.sqrt(s2)); num += r_ / s2; den += 1.0 / s2
        D[f"pop.{pop}.nfit"] = float(len([z for z in zs if -2 < z < 2])); D[f"pop.{pop}.zmax"] = sorted(zs)[-1]; D[f"pop.{pop}.wres"] = num / den
    D["cw.0"], D["cw.8"] = V["td1.nclose.0"] / V["td1.nwide.0"], V["td1.nclose.8"] / V["td1.nwide.8"]
    D["td2.Bz"] = V["td2.B"] / V["td2.B_sig"]
    D["pow.same"], D["pow.low"] = V["td2.pow.same"] * 100.0, V["td2.pow.low"] * 100.0
    D["tp6dev"] = max(max(abs(V[f"td2.pred.tp6c.{j}"] - V[f"td2.pred.none.{j}"]), abs(V[f"td2.pred.tp6a.{j}"] - V[f"td2.pred.none.{j}"])) for j in range(6))
    sg = sorted(V[f"td2.q4.{j}_sig"] for j in range(6)); D["q4sigmin"], D["q4sigmax"] = sg[0], sg[-1]
    mfs = sorted(V[f"td2.mf.{j}"] for j in range(8)); D["td2.mfmin"], D["td2.mfmax"] = mfs[0], mfs[-1]
    bl = [k for k in keys if ".w.BL" in k and ".close." not in k]
    D["q3.bl_wr"] = float(len(bl)); D["q3.bl_below"] = float(sum(1 for k in bl if W[k] == "BELOW IT"))
    return D


def G_of(F):
    V, D = F["values"], F["derived"]
    return lambda k: float(D[k[2:]]) if k.startswith("d.") else float(V[k])


def fmt(expr, F):
    G = G_of(F); RN = {r_[0]: str(j + 1) for j, r_ in enumerate(F["refs"])}
    env = {"v": lambda k, nd=3: f"{G(k):+.{nd}f}", "n": lambda k, nd=3: f"{G(k):.{nd}f}", "s": lambda k: f"{G(k):+.1f}",
           "a": lambda k: f"{abs(G(k)):.1f}", "i": lambda k: f"{int(round(G(k))):,}",
           "e": lambda k, nd=2: f"{G(k):.{nd}e}".split("e")[0], "t": lambda k: None, "r": lambda k: None, "ref": lambda k: None,
           "w": lambda k: F["words"][k], "c": lambda k: F["commits"][k], "rn": lambda k: RN[k]}
    return eval(expr, env)


def _tex_plain(t):
    t = t.replace("*", "")
    t = t.replace("\\", "\\textbackslash{}").replace("&", "\\&").replace("%", "\\%").replace("#", "\\#").replace("_", "\\_")
    t = t.replace("\u2013", "--").replace("<=", "$\\le$").replace(">=", "$\\ge$").replace("+-", "$\\pm$")
    t = re.sub(r"(?<![\\$])([<>|])", r"$\1$", t)
    return t.replace("\u2020", "$^{\\dagger}$").replace("\u2248", "$\\approx$")


def tex_of(expr, F, nth):
    """The TeX the build must have written for one placeholder (None: accept any text)."""
    e_ = expr.strip()
    if e_ == "NTH": return str(nth)
    if e_ == "REFS": return None                                 # checked by A14
    m = re.match(r"(\w+)\((.*)\)$", e_); f, args = m.group(1), eval(f"({m.group(2)},)")
    if f == "t":
        raw = F["text"][args[0]]; return raw if "$" in raw else _tex_plain(raw)
    if f == "r": return F["text"][args[0]]
    if f == "w": return _tex_plain(F["words"][args[0]]).replace("$\\pm$", "+-")
    if f == "c": return "\\texttt{" + F["commits"][args[0]] + "}"
    if f == "e":
        G = G_of(F); nd = args[1] if len(args) > 1 else 2; m_, x_ = f"{G(args[0]):.{nd}e}".split("e"); return f"{m_}\\times10^{{{int(x_)}}}"
    return fmt(e_, F)


ALT_KEY = re.compile(r"\.alt\b|\.alt\.|TP6a|BLa\b")
def twin_of(k):
    return k.replace(".alt", ".canonical").replace("TP6a", "TP6c").replace("BLa", "BLc")


def sigma_ok(k, s_):
    cands = {k + "_sig", k + "_sem", re.sub(r"\.l$", ".s", k), re.sub(r"\.f$", ".sf", k), re.sub(r"\.Dm$", ".sem", k),
             re.sub(r"\.all$", ".all_sig", k)}
    special = {"fa2.D1": "fa2.s1", "fa1.duv": "fa1.duv_sig", "td1.sp.second": "td1.sp.sem", "d.f_pct": "d.sf_pct",
               "fa2.cross": "fa2.cross_sig", "td1.res.duv": "td1.res.duv_sig"}
    return s_ in cands or special.get(k) == s_


def placement_rules(body, keys_all):
    bad = []
    for ln, line in enumerate(body.splitlines(), 1):
        ph = [(m.start(), m.group(1), m.group(0)) for m in re.finditer(r"<<\w+\('([^']+)'[^>]*\)>>", line)]
        names = [k for _, k, _ in ph]
        for idx, (pos, k, p0) in enumerate(ph):
            if ALT_KEY.search(k):
                tw = twin_of(k)
                if tw in keys_all and tw not in names[:idx]:
                    bad.append(f"l{ln}: {k} before (or without) its canonical twin")
                if "&" not in line and not ("canonical" in line and "alt" in line):
                    bad.append(f"l{ln}: {k} on a line without the words canonical and alt")
            tail = line[pos + len(p0):pos + len(p0) + 6]
            if tail.startswith(" \\pm <<") or tail.startswith("\\pm <<"):
                s_ = ph[idx + 1][1] if idx + 1 < len(ph) else None
                if not sigma_ok(k, s_): bad.append(f"l{ln}: {k} +- {s_}")
    return bad


def json_route(F, js):
    """A12: json values re-read by this file's own key map (independent of WBD1_sources.py)."""
    V = F["values"]; M = {}
    fa2, td1, td1t, fa1w, fa1r = js["fa2"], js["td1"], js["td1t"], js["fa1w"], js["fa1r"]
    M["fa2.D1"], M["fa2.s1"], M["fa2.z1"] = fa2["Q1"]["D1"], fa2["Q1"]["s1"], fa2["Q1"]["z"]
    for k in ("g_only", "Mabs_only", "unmatched", "fine_10x8", "fa1_cell_convention"):
        M[f"fa2.info.{k}"], M[f"fa2.info.{k}_sig"] = fa2["Q1"]["info"][k]["val"], fa2["Q1"]["info"][k]["sig"]
    for k, x in fa2["Q2"].items():
        M[f"fa2.{k}"], M[f"fa2.{k}_sig"] = x["val"], x["sig"]
    for k, x in fa2["Q3"]["configs"].items():
        M[f"fa2.{k}"], M[f"fa2.{k}_sig"] = x["val"], x["sig"]
    M["fa2.cross"], M["fa2.cross_sig"] = fa2["Q3"]["crossing"]["delta0"], fa2["Q3"]["crossing"]["sigma"]
    for k in ("Dabs", "Dapp"):
        M[f"fa2.{k}"], M[f"fa2.{k}_sig"] = fa2["Q4"][k]["val"], fa2["Q4"][k]["sig"]
    M["fa2.q4.fracU"], M["fa2.q4.fracV"] = fa2["Q4"]["frac"]["U"], fa2["Q4"]["frac"]["V"]
    for k in ("d01", "d12", "d23", "d03", "C"):
        M[f"fa2.{k}"], M[f"fa2.{k}_sig"] = fa2["Q5"]["eval"][k][0], fa2["Q5"]["eval"][k][1]
    for j in range(9):
        M[f"fa2.lev9.{j}"], M[f"fa2.lev9.{j}_sig"] = fa2["Q5"]["levels9"][j]
    M["fa1.duv"], M["fa1.duv_sig"] = fa1w["UV"]["alt"]["D"], fa1w["UV"]["alt"]["sig"]
    for ft in FT:
        M[f"fa1.V.{ft}.powerG"] = fa1w["V"][ft]["power_G"]
    for row in ("AmA", "G_m", "S_m"):
        M[f"fa1.V.{row}"], M[f"fa1.V.{row}_sig"] = fa1r["rows"]["V"][row]["val"], fa1r["rows"]["V"][row]["sig"]
    for pop in ("C", "HI", "LO", "F_hi", "NV", "NR", "DF"):
        M[f"td1.{pop}.Dm"] = td1["Q1"][pop]["Dm"]
    for pop in ("C", "HI", "LO", "F_hi"):
        M[f"td1.{pop}.sem"], M[f"td1.{pop}.f"], M[f"td1.{pop}.sf"], M[f"td1.{pop}.z"] = (td1["Q1"][pop][x] for x in ("sem", "f", "sf", "z"))
    M["td1.sp.main"], M["td1.sp.second"] = td1["second_path"]["main"], td1["second_path"]["second"]
    M["td1.data.duv"], M["td1.data.duv_sig"] = td1["data"]["DUV"][0], td1["data"]["DUV"][1]
    for p_ in POOLS:
        for j in range(9):
            M[f"td1.data.{p_}.{j}"], M[f"td1.data.{p_}.{j}_sig"] = td1["data"]["lev"][p_][j], td1["data"]["sig"][p_][j]
            q = td1["Q2"][p_]["C"]
            M[f"td1.mod.{p_}.{j}"], M[f"td1.res.{p_}.{j}"], M[f"td1.res.{p_}.{j}_sig"] = q["model"][j], q["resid"][j], q["sig"][j]
        M[f"td1.res.{p_}.all"], M[f"td1.res.{p_}.all_sig"] = td1["Q2"][p_]["C"]["overall"]
    M["td1.res.duv"], M["td1.res.duv_sig"] = td1["Q2"]["DUV"]["C"]["resid"], td1["Q2"]["DUV"]["C"]["sig"]
    M["td1.slope.data"], M["td1.slope.data_sig"] = td1["data"]["limits"]["wide"]["B"]
    M["td1.slope.C"] = td1["Q1B"]["C"]["Bm"]
    for st in POOLS:
        for fm in ("L1", "L2", "D", "D2"):
            q = td1["Q3"][st][fm]; k = f"td1.q3.{st}.{fm}"
            M[k + ".l"], M[k + ".s"], M[k + ".seff"], M[k + ".zN"], M[k + ".zC"] = q["l"], q["s"], q["sig_eff"], q["zN"], q["zC"]
            for fam in ("N", "C", "TP6c", "TP6a", "BLc", "BLa"):
                M[k + f".mu.{fam}"] = q["mu"][fam][0]
            for tp in ("TP6c", "TP6a", "BLc", "BLa"):
                M[k + f".sep.{tp}"], M[k + f".zT.{tp}"] = q["words"][tp]["sep"], q["words"][tp]["zT"]
    for tp in ("TP6c", "TP6a", "BLc", "BLa"):
        p = td1t["POW"][tp]["wide"]["L1"]
        M[f"td1.pow.{tp}.sep"], M[f"td1.pow.{tp}.PAT"], M[f"td1.pow.{tp}.FAC"], M[f"td1.pow.{tp}.FAN"] = p["sep"], p["P_AT"], p["P_FA_C"], p["P_FA_N"]
    for j in range(9):
        M[f"td1.x.{j}"] = td1t["X"]["wide"][j]
        for k_ in ("pair", "f7", "f8", "f13", "vadd"):
            M[f"td1.diag.{j}.{k_}"] = td1t["DIAG"][j]["wide"][k_]
    td2, td2t = js["td2"], js["td2t"]
    pm = td2["Q1"]["P_main"]
    for j in range(8):
        for k in ("frac", "mf", "l", "s"):
            M[f"td2.{k}.{j}"] = pm[k][j]
    M["td2.B"], M["td2.B_sig"] = pm["B"]
    M["td2.S"], M["td2.S_sig"] = td2["Q3"]["S"], td2["Q3"]["sS"]
    M["td2.Slo"], M["td2.Shi"] = td2["Q3"]["bound"]; M["td2.Sflo"], M["td2.Sfhi"] = td2["Q3"]["bound_frac"]
    for j in range(6):
        M[f"td2.q4.{j}"], M[f"td2.q4.{j}_sig"] = td2["Q4"]["bins"][j][0], td2["Q4"]["bins"][j][1]
        for k in ("none", "tp6c", "tp6a", "trend", "low"):
            M[f"td2.pred.{k}.{j}"] = td2t["twins"][k]["q4_bins"][j]
        M[f"td2.pred.C.{j}"] = td2t["companions"]["C"]["q4_bins"][j]
    M["td2.L1"], M["td2.L1_sig"] = td2["Q2"]["P_main"]["L1"]["l"], td2["Q2"]["P_main"]["L1"]["s"]
    for fam, (mu, _) in td2["Q2"]["P_main"]["L1"]["mu"].items():
        M[f"td2.mu.{fam}"] = mu
    M["td2.BLa.LO.sep"] = td2["Q2"]["P_main"]["L1"]["words"]["BLa"]["per"]["LO"]["sep"]
    M["td2.c3.B"], M["td2.c3.B_sig"] = td2["Q5"]["C3"]["B"], td2["Q5"]["C3"]["se"]
    for pop in ("C", "HI", "LO"):
        M[f"td2.compB.{pop}"] = td2t["companions"][pop]["P_main_B"]
    for pop in ("C", "HI", "LO", "F_hi"):
        M[f"td1.R.{pop}"] = td1["MOD"][pop]["R"]
        M[f"td1.pop.{pop}.limL1"] = td1["MOD"][pop]["lim"]["wide"]["L1"][0]
        for j in range(9):
            M[f"td1.pop.{pop}.wide.{j}"] = td1["MOD"][pop]["lev"]["wide"][0][j]
    M["td1.Bclose.data"], M["td1.Bclose.data_sig"] = td1["data"]["limits"]["close"]["B"]
    miss = [k for k, x in M.items() if k not in V or abs(float(x) - float(V[k])) > 1e-12 * max(1.0, abs(float(x)))]
    return M, miss


def ref_entry_own(wbp, eid):
    """This file's own reading of one PRIOR_ART.md entry and its status."""
    if eid.startswith("A"):
        m = re.search(r"^\| " + eid + r" \| ([^|]+) \|", wbp, re.M); entry = m.group(1)
    else:
        head = {"BBEL": "**Belokurov", "BSHE": "**Shepherd", "BELB": "**El-Badry 2024"}[eid]
        i = wbp.index(head); entry = " ".join(wbp[i:wbp.index("\n- ", i)].split())
    return entry


def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; V = F["values"]; W = F["words"]
    nth = A["lean"].count("\ntheorem ")
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    fr = A["fresh"]; parts = ("values", "words", "wsrc", "text", "ftag", "commits", "sources")
    bad = [f"{p}:{k}" for p in parts for k in set(F.get(p, {})) | set(fr.get(p, {})) if F.get(p, {}).get(k) != fr.get(p, {}).get(k)]
    bad += ["refs"] if F.get("refs") != fr.get("refs") else []
    chk("A2 every fact re-read in a fresh process from the sources equals WBD1_facts.json", fr and not bad,
        f"{sum(len(F[p]) for p in parts)} entries; differ {bad[:4]}")
    nc = [k for k in F["sources"] if not (F["sources"][k] == A["pinblob"].get(k) == A["disk"].get(k))]
    pin_ok = is_public(F.get("pin", ""))
    named = set(F["commits"].values()) | set(A["mani"]["cited_not_archived"].values())
    off = sorted(c_ for c_ in named if not is_public(c_))
    kit_bad = [fn for fn in KIT_SRC if A["kit_head"].get(fn) is None or A["kit_head"][fn] != A["kit_disk"].get(fn)]
    chk("A3 sources: facts sha256 = blob at the public pin = disk; pin and every commit named on origin/main; kit sources = HEAD",
        F["sources"] and not nc and pin_ok and not off and not kit_bad,
        f"{len(F['sources'])} files at {F.get('pin')}; not clean {nc[:3]}; commits off the public branch {off[:3]}; kit not at HEAD {kit_bad[:3]}")
    miss = [k for k, wv in W.items() if wv not in A["srctext"].get(F["wsrc"].get(k), "")]
    chk("A4 every lane word appears verbatim in its lane's file (blob at the pin)", W and not miss, f"{len(W)} words; missing {miss[:4]}")
    D = recompute(V, W)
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
    for kind, key, nd, val in re.findall(r"/- printed (\w) (\S+) (\S+) -/ \(([^ ]+) : ℝ\)", A["lean"]):
        expr = {"n": f"n({key!r},{nd})", "a": f"a({key!r})", "s": f"s({key!r})", "v": f"v({key!r},{nd})"}[kind]
        if fmt(expr, F).lstrip("+") != val: bad7.append(key)
    tie = all(t_.splitlines()[0] == f"sha256 {fn} {hashlib.sha256(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}"
              for t_, fn in ((A["c"], "WBD1.lean"), (A["cm"], "WBD1_MUTATE.lean")))
    tie = tie and hashlib.sha256(A["lean"].encode()).hexdigest() == A["c"].splitlines()[0].split()[-1]
    lines = A["mut"].splitlines()
    starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
    errl = {int(m.group(1)) for m in re.finditer(r"WBD1_MUTATE\.lean:(\d+):\d+: error", A["cm"])}
    hit = sum(any(starts[j] <= e < starts[j + 1] for e in errl) for j in range(len(starts) - 1))
    chk("A7 Lean literals = facts and printed roundings; compile outputs carry the sha256 of the file compiled; certificate compiles (no error, no sorry); mutant fails on every theorem",
        lits and not bad7 and tie and A["c"].strip().endswith("exit 0") and "error" not in A["c"] and "sorry" not in A["c"]
        and not A["cm"].strip().endswith("exit 0") and hit == nth == A["mut"].count("\ntheorem ") and nth > 0,
        f"{len(lits)} fact literals, {nth} theorems, mutant theorems with an error {hit}; tie {tie}; bad {bad7[:4]}")
    p1 = A["p1"]; cut = p1.find("Summary.")
    frozen = [W[k] for k in ("fa1.U.canonical", "fa1.U.alt", "fa1.V.canonical", "fa1.V.alt", "fa1.UV.canonical", "fa2.Q1", "fa2.overall",
                             "fa2.Q5", "td2.q1", "td2.q2.TP6c.L1", "td2.q2.BLc.L1", "td2.q2.BLa.L1", "td2.q3", "td2.q4", "td2.q5c",
                             "td1.q1.word", "td1.q3.wide.L1.w.TP6c", "td1.q3.wide.L1.w.BLc")]
    labels = ["Information only", "POST HOC, not blind", "Frozen words first", "information only", "No registered label changes",
              "FITTED", "never pooled", "adopts nothing", "never a particle"]
    m8 = [s_ for s_ in frozen + labels if s_ not in p1[:cut]] if cut > 0 else ["no Summary on page one"]
    order = cut > 0 and p1.find("Frozen words first") < min(p1.find(norm(f_)) for f_ in frozen) and max(p1.find(norm(f_)) for f_ in frozen) < p1.find("Every other reading")
    chk("A8 page one: every frozen word in the status paragraph before the summary, frozen words before the first information reading; status labels",
        not m8 and order, f"missing {m8[:4]}; order {order}")
    strip_words = sorted(set(W.values()) | {norm(x) for x in F["text"].values()} | {norm(r_[2]) for r_ in F["refs"]} | {norm(r_[3]) for r_ in F["refs"]}, key=len, reverse=True)
    def strip(b):
        b = norm(b)
        for wv in strip_words: b = b.replace(wv, " ")
        return b.lower()
    md = A["meta"]["metadata"]
    blobs = {"note prose (tex)": A["tex"], "pdf": A["pdftext"], "meta": md["title"] + " " + md["description"]}
    hits = [f"{k}:{s_}" for k, b in blobs.items() for s_ in FORBID if s_ in strip(b)]
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        zb = {nm: z.read(nm) for nm in z.namelist()}
    homes = [f"zip:{nm}" for nm, b in zb.items() if HOME.search(b)] + [f"kit:{fn}" for fn, b in A["kitfiles"].items() if HOME.search(b)]
    homes += ["pdf"] if HOME.search(A["pdftext"].encode()) else []
    homes += ["meta"] if HOME.search(json.dumps(A["meta"], ensure_ascii=False).encode()) else []
    chk("A9 no forbidden word in the note's own prose, PDF text or metadata (lane words, fact texts and reference fields removed first); no home path, e-mail address or username in the kit, PDF, metadata or archive",
        not hits and not homes, ", ".join((hits + homes)[:5]))
    zman = {nm.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for nm, b in zb.items()}
    mani = A["mani"]; cited = mani["cited_not_archived"]; ctxt = zb.get("WBD1/CITED_NOT_ARCHIVED.txt", b"").decode()
    arch_bad = [r_ for r_ in mani["archived"] if r_ in F["sources"] and mani["archived"][r_] != F["sources"][r_]]
    cite_bad = [r_ for r_, h in cited.items() if f"{r_} @ {h}" not in ctxt or r_ in zman or not is_public(h) or blob(h, r_) is None
                or (r_ in F["sources"] and hashlib.sha256(blob(h, r_)).hexdigest() != F["sources"][r_])]
    arch_bad += [r_ for r_ in mani["archived"] if "/" in r_ and not r_.startswith(REL + "/") and r_ not in F["sources"]
                 and hashlib.sha256(blob(F["pin"], r_) or b"").hexdigest() != mani["archived"][r_]]
    owner_pat = re.compile(r"(?:owner's words:?|owner:|owner typed|owner's typed words in its chat:|relaying the owner's)\s*(?:>\s*)?\"([^\"]{2,120})\"")
    leak = [nm for nm, b in zb.items() if owner_pat.search(" ".join(b.decode("utf-8", "replace").split()))]
    rel_ids = {r_["identifier"] for r_ in md.get("related_identifiers", [])}
    k1 = A["kil1"]["metadata"]
    chk("A10 archive = manifest = bytes; context and owner-quoting files cited at public commits whose blob = the file read, not archived; metadata standalone with KIL1's creators and licence, related to both earlier DOIs",
        zman == mani["archived"] and not arch_bad and cited and not cite_bad and not leak
        and md["creators"] == k1["creators"] and md["license"] == k1["license"]
        and "NEW standalone record" in A["meta"]["built_from"]["record"] and {F["text"]["doi.first1"], F["text"]["doi.xa1"]} <= rel_ids
        and md["description"].endswith("Adopts nothing.</p>"),
        f"{len(zman)} archived, {len(cited)} cited; bad archive {arch_bad[:2]}; bad citations {cite_bad[:2]}; owner words {leak[:2]}")
    pat, segs = "", re.split(r"<<(.+?)>>", A["body"])
    for j, sg in enumerate(segs):
        if j % 2 == 0: pat += re.escape(sg)
        else:
            tx = tex_of(sg, F, nth); pat += "(.*?)" if tx is None else re.escape(tx)
    refill = re.fullmatch(pat, A["tex"], re.S) is not None
    pr = placement_rules(A["body"], set(V) | set(W) | {"d." + k for k in F["derived"]})
    chk("A11 placement: the TeX equals the body re-filled by this file's own formatting; footing and sigma rules on the body hold",
        refill and not pr, f"refill {'equal' if refill else 'DIFFERS'}; rule violations {pr[:3]}")
    M, miss12 = json_route(F, A["js"])
    chk("A12 second extraction route: json values re-read by this file's own key map", not miss12, f"{len(M)} values; differ {miss12[:4]}")
    allowed = {re.sub(r"^[+-]", "", nd) for _, nd in F["printed"] + F.get("printed_meta", []) if nd}
    textnums = set(re.findall(r"\d{1,3}(?:,\d{3})+|\d+(?:\.\d+)?", " ".join(F["text"].values()) + " " + " ".join(W.values()) + " " + " ".join(r_[2] for r_ in F["refs"])))
    ptn = re.sub(r"×\s?10\s?-?\d+", "×10^e", pt)
    decs = set(re.findall(r"(?<![\w.])\d+\.\d+(?![\w])", ptn))
    ints = set(re.findall(r"(?<![\w.,])(\d{1,3}(?:,\d{3})+|\d{3,})(?![\w.,]\d|[\w])", ptn))
    sd = sorted(d_ for d_ in decs if d_ not in allowed and d_ not in TYPED_DEC and d_ not in textnums)
    si = sorted(i_ for i_ in ints if i_ not in allowed and i_ not in TYPED_INT and i_ not in textnums)
    chk("A13 every decimal and every 3+ digit integer in the PDF text is a printed needle, a fact text, or on the typed list",
        not sd and not si, f"{len(decs)} decimals, {len(ints)} integers; stray {sd[:4]} {si[:4]}")
    wbp, rck = A["wbp"], A["rck"]; bad14 = []
    blk = rck[rck.index("## Ready-to-use reference block"):rck.index("Acknowledgement: the text quoted in section C")]
    lines_ = {int(a_): b_ for a_, b_ in re.findall(r"^(\d+)\. (.+)$", blk, re.M)}
    cnt = " ".join(rck[rck.index("**Count:**"):rck.index("## Every DIFFERS")].split())
    want = {}
    for x in re.search(r"page \*\*\d+\*\* \(([\d, ]+)\)", cnt).group(1).split(","): want[int(x)] = "read on two pages"
    want[int(re.search(r"DIFFERS \d+\*\* \((\d+):", cnt).group(1))] = "read on two pages; author order differs between them, the publisher's printed"
    for x in re.search(r"\((\d+), (\d+), (\d+): every bibliographic", cnt).groups(): want[int(x)] = "read on two pages; arXiv id on arXiv pages only"
    for x in re.search(r"; (\d+), (\d+): arXiv only", cnt).groups(): want[int(x)] = "read on arXiv pages only"
    want[int(re.search(r"; (\d+): article number", cnt).group(1))] = "read on two pages except the article number"
    want[int(re.search(r"; (\d+): arXiv id on arXiv only, and a journal", cnt).group(1))] = "journal fields on one page (Crossref); arXiv id on arXiv pages only"
    dtab = rck[rck.index("## D. References a referee"):rck.index("## Ready-to-use reference block")]
    def prn(x):                                       # the printed reference line, normalised as the PDF text is
        x = re.sub(r"^\([^)]*\) ", "", x).replace("; ", ", ").replace("*", "")
        return norm(x.replace("--", "\u2013").replace('"', "\u201d")).replace("\u201d", '"')
    ptq = pt.replace("\u201c", '"').replace("\u201d", '"')
    for key, src, txt, label in F["refs"]:
        m_ = re.match(r"REFCHECK block (\d+)$", src)
        if m_:
            n_ = int(m_.group(1))
            if lines_.get(n_, "").rstrip(".") != txt: bad14.append(f"{key}: text not REFCHECK line {n_}")
            if n_ in want and label != want[n_]: bad14.append(f"{key}: label {label!r} != {want[n_]!r}")
            if n_ not in want and n_ not in (12, 13, 15): bad14.append(f"{key}: block line {n_} not allowed")
        elif src.startswith("REFCHECK section D"):
            tag = src.split()[3]
            row = re.search(r"^\| " + tag + r" \|.*$", dtab, re.M)
            if not row or txt not in row.group(0) or "READ ON THE PAGE" not in row.group(0) or label != "read on one page": bad14.append(f"{key}: not REFCHECK {tag}")
        elif src.startswith("PRIOR_ART.md "):
            tag = src.split()[1]
            row = re.search(r"^\| " + tag + r" \| ([^|]+) \|(.*)$", wbp, re.M)
            st_ok = (row and row.group(2).rstrip().endswith("READ ON THE PAGE |")) or re.search(r"^\| " + tag + r" [^|]+\| READ ON THE PAGE \|", wbp, re.M)
            if not row or row.group(1).strip() != txt or not st_ok or not label.startswith("read on one page in the first look-up"):
                bad14.append(f"{key}: not PRIOR_ART {tag} read on the page")
        else:
            bad14.append(f"{key}: unknown source {src}")
        line_pdf = prn(txt) + ". [" + norm(label) + "]"
        if norm(line_pdf).replace(" ", "") not in ptq.replace(" ", ""): bad14.append(f"{key}: printed line not in the PDF")
    wflat, rflat = " ".join(wbp.split()), " ".join(rck.split())
    stmt_bad = [k for k, x in F["text"].items() if k.startswith(("wbp.", "rc.")) and not k.endswith((".entry", ".status"))
                and k not in ("rc.ack", "rc.ack_tex") and " ".join(x.split()) not in wflat and " ".join(x.split()) not in rflat]
    one = "two PROVISIONAL web look-ups" in pt and "must be checked by a person" in pt
    chk("A14 references only from REFCHECK.md (block lines 1-13, 15; section D rows read on the page) or PRIOR_ART.md (read on the page); page-count labels as REFCHECK.md's count gives them; each printed line in the PDF; every prior-art statement verbatim in a look-up file",
        F["refs"] and not bad14 and not stmt_bad and one, f"{len(F['refs'])} references; bad {bad14[:3]}; statements {stmt_bad[:3]}; look-up note {one}")
    chk("A15 at most 6 pages (D2); metadata title in the PDF text; README banner and metadata say DRAFT, NOT PUBLISHED",
        A["npages"] <= 6 and norm(md["title"]).replace("-", "") in pt.replace("-", "") and "DRAFT, NOT PUBLISHED" in A["readme"][:400]
        and A["meta"]["built_from"]["status"] == "DRAFT, NOT PUBLISHED", f"pages {A['npages']}")
    # A16: sky counts printed equal counts in the lanes' files (review finding 4)
    js = A["js"]
    allowed_sky = {int(x["R"]) for x in js["td1"]["MOD"].values()} | {int(v_["L1"]["R"]) for v_ in js["td2t"]["CAL"]["P_main"].values()}
    allowed_sky |= {int(m_) for m_ in re.findall(r"U (\d+)/\1, V \1/\1 \(PASS\)", A["fa2t"])} | {len(re.findall(r"^  T-N sky \d+:", A["fa2t"], re.M))}
    printed_sky = [int(m_) for m_ in re.findall(r"(\d+)(?: [a-z]+){0,3} skies", pt)]
    bad16 = [x for x in printed_sky if x not in allowed_sky]
    chk("A16 every sky count printed (N ... skies) equals a sky count in the lanes' files (td1 MOD R, td2 CAL R, DR4FA2's 64 and 10 twin skies)",
        printed_sky and not bad16, f"printed {sorted(set(printed_sky))}; allowed {sorted(allowed_sky)}; bad {bad16}")
    # A17: archive scan and commit map (findings 5, 17)
    user = re.escape(os.path.basename(os.path.expanduser("~"))).encode()
    scan = re.compile(rb"/Use" rb"rs/|/ho" rb"me/[a-z]|" + user + rb"|[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[a-z]{2,}")
    dirty = [nm for nm, b in zb.items() if scan.search(b) or owner_pat.search(" ".join(b.decode("utf-8", "replace").split()))]
    hexc = re.compile(rb"(?<![0-9a-fA-F])([0-9a-f]{10})(?![0-9a-fA-F])")
    unmapped = []
    for nm, b in zb.items():
        if nm.endswith(("COMMIT_MAP.txt", "WBD1_commit_map.json")): continue
        for h in set(x.decode() for x in hexc.findall(b)):
            if git("cat-file", "-e", h + "^{commit}").returncode != 0 or is_public(h): continue
            tw = A["cmap"].get(h, {}).get("public")
            ok = tw is not None and is_public(tw) and git("log", "-1", "--format=%s", tw).stdout == git("log", "-1", "--format=%s", h).stdout
            if not ok and h not in A["cmap"]: unmapped.append(h)
            elif tw is not None and not ok: unmapped.append(h + "(twin wrong)")
    cmtxt = zb.get("WBD1/COMMIT_MAP.txt", b"").decode()
    maptxt_ok = all(f"{h} -> {v['public'] or 'none'}" in cmtxt for h, v in A["cmap"].items())
    code_in = [nm for nm in zb if nm.endswith(".py") and "/DR4" in nm]
    chk("A17 archive: no home path, username, e-mail address or owner chat quote in any archived file; every non-public commit hash inside an archived file has its public twin (same subject) in COMMIT_MAP.txt; the analysis code is archived",
        not dirty and not unmapped and maptxt_ok and len(code_in) >= 20, f"dirty {dirty[:3]}; unmapped {unmapped[:3]}; map text {maptxt_ok}; code files {len(code_in)}")
    # A18: Gaia acknowledgement character for character (REFCHECK.md section C)
    q_plain = rck[rck.index("**Acknowledgement text**"):].split("\n> ", 1)[1].split("\n")[0].strip()
    q_tex = rck[rck.index("LaTeX version as given on the same page:"):].split("```\n", 1)[1].split("```")[0].rstrip("\n")
    nows = lambda x: re.sub(r"\s+", "", x)
    ok18 = q_tex in A["tex"] and F["text"]["rc.ack_tex"] == q_tex and F["text"]["rc.ack"] == q_plain and nows(q_plain) in nows(A["pdftext_raw"])
    chk("A18 Gaia acknowledgement: the TeX holds REFCHECK.md's LaTeX version verbatim, and the PDF text equals its plain version character for character (whitespace aside)", ok18)
    return out


def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {nm}" + (f"  ({m})" if m else "") for nm, ok, m in res]
    npass = sum(ok for _, ok, _ in res)
    return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"


if __name__ == "__main__":
    A = load()
    if "--twin" not in sys.argv:
        lines, ok, last = report(audit(A), "AUDIT")
        txt = "\n".join(["WBD1 deposit audit (DRAFT, NOT PUBLISHED)"] + lines + [last]); print(txt)
        open(os.path.join(HERE, "WBD1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
    TW = []
    B = copy.deepcopy(A); B["F"]["values"]["fa2.D1"] += 0.001; TW.append(("T-a one number changed (DR4FA2 D_UV + 0.001 in the facts)", B))
    B = copy.deepcopy(A); B["F"]["words"]["fa2.overall"] = "PARTLY CARRIED"; TW.append(("T-b one word changed (DR4FA2 overall -> PARTLY CARRIED)", B))
    signed = [nd for ex, nd in A["F"]["printed"] if nd and ex.startswith("v(") and A["pdftext"].count(nd) == 1 and nd.startswith("+")]
    tgt = signed[0]; flip = "-" + tgt[1:]
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace(tgt, flip); TW.append((f"T-c one sign flipped in the PDF text ({tgt} -> {flip})", B))
    k0 = sorted(A["F"]["sources"])[0]; B = copy.deepcopy(A); B["F"]["sources"][k0] = "0" * 64; TW.append((f"T-d one source hash changed ({os.path.basename(k0)})", B))
    B = copy.deepcopy(A)
    for X in (B["F"], B["fresh"]): X["values"]["td1.C.Dm"] = X["values"]["td1.HI.Dm"]
    TW.append(("T-e a value read from the wrong json key (central model D_UV <- HI corner; facts and fresh re-read agree)", B))
    B = copy.deepcopy(A); a_, b_ = "+0.0635", "+0.0664"
    B["tex"] = B["tex"].replace(a_, "@@").replace(b_, a_).replace("@@", b_); TW.append(("T-f two values swapped in the TeX (Z4 and Z5)", B))
    B = copy.deepcopy(A); B["body"] = B["body"].replace("<<v('fa2.eTP6.canonical',4)>>$ (canonical) / $<<v('fa2.eTP6.alt',4)>>$ (alt)",
                                                       "<<v('fa2.eTP6.alt',4)>>$ (canonical) / $<<v('fa2.eTP6.canonical',4)>>$ (alt)", 1)
    TW.append(("T-g a footing label swapped (alt value under the canonical label)", B))
    B = copy.deepcopy(A); B["tex"] += "\nThis confirms the companion reading.\n"; TW.append(("T-h a forbidden word in the note's prose", B))
    B = copy.deepcopy(A); B["pdftext"] += " of 12,345 pairs at 0.777"; TW.append(("T-i a stray number in the PDF text", B))
    B = copy.deepcopy(A); B["F"]["refs"][2][2] = B["F"]["refs"][2][2].replace("ApJ, 952", "ApJ, 953"); TW.append(("T-j a reference field the look-up did not see (Chae 2023 ApJ 953)", B))
    B = copy.deepcopy(A); B["lean"] = re.sub(r"(/- fact fa2\.D1 -/ \()([^ ]+)", lambda m: m.group(1) + "0.0751", B["lean"], count=1); TW.append(("T-k a Lean literal moved off its fact", B))
    B = copy.deepcopy(A)
    for X in (B["F"], B["fresh"]): X["commits"]["FA1.crit"] = "e08b30c962"
    TW.append(("T-l a commit not on the public branch (DR4FA1's local criteria hash)", B))
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace("32 calibration skies", "42 calibration skies", 1)
    TW.append(("T-m a wrong sky count in a caption (32 -> 42 calibration skies)", B))
    B = copy.deepcopy(A); B["pdftext_raw"] = B["pdftext_raw"].replace("Multilateral", "Multilaterel", 1); TW.append(("T-n one character of the Gaia acknowledgement changed in the PDF", B))
    B = copy.deepcopy(A); k0 = sorted(k for k, v in A["cmap"].items() if "/DR4" in v["first_seen_in"])[0]; B["cmap"] = {k: v for k, v in B["cmap"].items() if k != k0}; TW.append(("T-o a local hash inside an archived file left out of the commit map", B))
    out = ["WBD1 deposit audit twins (DRAFT, NOT PUBLISHED)"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r_[0].split(" ")[0] for r_ in res if not r_[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
    open(os.path.join(HERE, "WBD1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
