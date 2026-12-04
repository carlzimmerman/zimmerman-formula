#!/usr/bin/env python3
"""KIL1 deposit kit (DRAFT, NOT PUBLISHED), step 2: audit; with --twin, the planted errors that must make it fail.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py         -> KIL1_audit.out
  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py --twin  -> KIL1_audit_MUTATE.out

Run after the kit is committed (A3 compares every source, the kit's own source files included, with HEAD).
Checks (FROZEN_CRITERIA.md section 4, extended by DEPARTURES D7):
 A1 build FINAL; A2 facts re-read in a fresh process equal KIL1_facts.json; A3 each source's sha256: facts = disk = HEAD;
 A4 every lane word verbatim in its lane file; A5 derived values recomputed by this file's own code; A6 printed needles
 re-format from the facts and appear in the PDF text; A7 Lean literals equal facts / printed roundings, certificate
 compiles, mutant fails on every theorem; A8 page one banner, frozen words, the catalogue authors' own 0.3 Mpc caveat;
 A9 no forbidden word in the note's own prose, PDF text or metadata (lane words removed first); A10 archive = manifest,
 files quoting the owner's chat words cited not archived, metadata standalone with FBL1's creators and licence;
 A11 placement: (a) the generated TeX equals the body re-filled by this file's own formatting, (b) placement rules on
 the body (footing twins, +- sigma pairs, (A-1)/sigma brackets, per-bin anchors, table-row labels);
 A12 a second extraction route: json-sourced values re-read by this file's own key map;
 A13 strict number check: every decimal and every integer of 3+ digits in the PDF text is a printed needle, a fact text,
 or on the typed list below.
Twins (each must fail at least one check): a number, a word, a sign, a source hash, a forbidden word, a Lean literal,
a value read from the wrong json key, two values swapped in the TeX, a wrong-footing placeholder in the body, a stray
integer in the PDF text. Nothing is deposited; Zenodo is never contacted.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, hashlib, io, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PDF = "KIL1_kids_isolation_leakage_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "KIL1_archive_2026.zip"
FBL1_META = "closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.zenodo.json"
KIT_DIR = os.path.relpath(HERE, ROOT) + "/"
FT = ("canonical", "alt")
FORBID = ("/" "users/", "cold dark matter", "cdm-like", "confirm", "support", "rules out", "ruled out", "rule out",
          "closes", "closed", "close the", "proves", "proven", "prove ", "favour", "favor", "we adopt", "is adopted here")
# Typed numbers allowed in the PDF text (A13), each a label or definition, not a measurement.
TYPED_DEC = {"0.001": "footing agreement bound on HFG1's split (Lean)", "0.01": "p line", "0.08": "radius-group edge", "0.13": "radius-group edge", "0.45": "radius-group edge",
             "0.5": "radius-group edge", "1.1": "radius-group edge", "1.3": "radius-group edge", "2.7": "radius-group edge",
             "0.3": "B21's trusted scale (as transcribed); the review's Omega_m", "0.7": "the review's h", "5.41": "FITTED constant",
             "2106.11677": "B21's arXiv id"}
TYPED_INT = {"2021": "B21's year", "2026": "the date", "650": "A&A volume"}
JSON = {"ksi1": "closure_2026_12_03/KSI1_kids_spectroscopic_isolation/ksi1.json",
        "ksy1": "closure_2026_12_03/KSY1_kids_outer_systematics/ksy1.json",
        "t2d6": "closure_2026_12_03/KSY1_kids_outer_systematics/ksy1_t2_d6.json",
        "ksi2": "closure_2026_12_03/KSI2_where_the_gap_lives/ksi2.json",
        "count": "closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_count_overlap.json",
        "hfg1": "closure_2026_12_04/HFG1_host_free_g11a_own_errors/hfg1.json",
        "hfg1info": "closure_2026_12_04/HFG1_host_free_g11a_own_errors/hfg1_info_model.json"}
CITE = "closure_2026_12_04/KIL1C_citation_lookup/CITATIONS.md"
REFCHK = "closure_2026_12_04/REFCHK1_second_reference_check/REFCHECK.md"


def head_sha(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return hashlib.sha256(r.stdout).hexdigest() if r.returncode == 0 else None


def norm(s):
    for lig, rep in (("ﬀ", "ff"), ("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        s = s.replace(lig, rep)
    s = s.replace("\u2019", "'").replace("\u2018", "'")
    return " ".join(s.replace("−", "-").replace("–", "-").split())


def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "KIL1_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    F = json.load(open(os.path.join(HERE, "KIL1_facts.json")))
    mani = json.load(open(os.path.join(HERE, "KIL1_archive_manifest.json")))
    srcs = sorted(set(F["sources"]) | {k for k in mani["archived"] if not k.startswith(KIT_DIR) and "/" in k})
    return dict(F=F, fresh=fresh,
                lean=open(os.path.join(HERE, "KIL1.lean")).read(), mut=open(os.path.join(HERE, "KIL1_MUTATE.lean")).read(),
                c=open(os.path.join(HERE, "compile.txt")).read(), cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(),
                tex=open(os.path.join(HERE, TEX)).read(), body=open(os.path.join(HERE, "KIL1_note_body.tex")).read(),
                p1=norm(d[0].get_text()), pdftext=norm(" ".join(p.get_text() for p in d)),
                meta=json.load(open(os.path.join(HERE, "KIL1.zenodo.json"))), fbmeta=json.load(open(os.path.join(ROOT, FBL1_META))),
                build=open(os.path.join(HERE, "KIL1_build.out")).read(), mani=mani,
                head={k: head_sha(k) for k in srcs},
                disk={k: hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() for k in srcs},
                srctext={k: open(os.path.join(ROOT, k), encoding="utf-8").read() for k in srcs},
                js={k: json.loads(open(os.path.join(ROOT, p), encoding="utf-8").read().replace("NaN", "null")) for k, p in JSON.items()},
                zip=open(os.path.join(HERE, ZIP), "rb").read(), cite=open(os.path.join(ROOT, CITE), encoding="utf-8").read(),
                refchk=open(os.path.join(ROOT, REFCHK), encoding="utf-8").read())


def recompute(V):
    """Independent re-implementation of the derived arithmetic (FROZEN_CRITERIA.md section 3; D7)."""
    D = {}
    C, Cv, I = V["ksi1.n.C"], V["ksi1.n.C_vetoed"], V["ksi1.n.I"]
    D["pct_vetoed"] = Cv / C * 100.0
    D["pct_matched_any"] = V["ksi1.n.matched_any"] / V["ksi1.n.W10"] * 100.0
    D["pct_M"] = V["ksi1.n.M"] / V["ksi1.n.W10"] * 100.0
    D["pct_sat_in_M"] = V["ksi1.n.S_sat"] / V["ksi1.n.M"] * 100.0
    D["w10_outside_bins"] = V["ksy1.n.W10"] - (V["ksy1.bin1.HF.nW10"] + V["ksy1.bin2.HF.nW10"] + V["ksy1.bin3.HF.nW10"] + V["ksy1.bin4.HF.nW10"])
    D["hf_outside_bins"] = V["ksy1.n.HF"] - (V["ksy1.bin1.HF.n"] + V["ksy1.bin2.HF.n"] + V["ksy1.bin3.HF.n"] + V["ksy1.bin4.HF.n"])
    for b in range(1, 5):
        D[f"bin{b}.keep"] = V[f"ksy1.bin{b}.HF.n"] * 100.0 / V[f"ksy1.bin{b}.HF.nW10"]
    D["bite_z"] = (V["ksi1.bite.ratio"] - 1.0) / V["ksi1.bite.sigma"]
    D["MminusCS"] = V["ksi1.n.M"] - (V["ksi1.n.C"] + V["ksi1.n.S_sat"])
    D["CminusVI"] = C - (Cv + I)
    zs, hs = [], []
    for ft in FT:
        D[f"{ft}.w10_minus_M"] = V[f"ksy1.{ft}.W10.g1m"] - V[f"ksi1.{ft}.M.g1m"]
        for k, a, b in (("DCz", f"ksi1.{ft}.DC", f"ksi1.{ft}.DC_sig"), ("DIz", f"ksi1.{ft}.DI", f"ksi1.{ft}.DI_sig"),
                        ("ksi1null_z", f"ksi1.{ft}.null.delta", f"ksi1.{ft}.null.sigma"),
                        ("ksy1null_z", f"ksy1.{ft}.null.D", f"ksy1.{ft}.null.sigma"),
                        ("ksi2null_z", f"ksi2.null.{ft}.D", f"ksi2.null.{ft}.sigma")):
            D[f"{ft}.{k}"] = V[a] / V[b]
        D[f"{ft}.twoDI"] = V[f"ksi1.{ft}.DI_sig"] * 2.0
        D[f"{ft}.model_pct"] = V[f"hfg1.{ft}.split.model"] * 100.0 / V[f"hfg1.{ft}.split.D"]
        D[f"{ft}.split_model_abs"] = abs(V[f"hfg1.{ft}.split.model"])
        for g in ("G1M", "G3M"):
            for st in ("HF", "W10"):
                D[f"{ft}.a1.{g}.{st}"] = 0.0 - V[f"hfg1.{ft}.a1.{g}.{st}"]
        for r in ("f20", "f30", "HF"):
            D[f"{ft}.{r}.Dz"] = V[f"ksy1.{ft}.{r}.D"] / V[f"ksy1.{ft}.{r}.D_sig"]
        D[f"{ft}.t2bound"] = V[f"ksy1.t2.{ft}.sigma"] * 2.0 / V[f"ksy1.t2.{ft}.gap"]
        for sp in ("SKY", "BRIGHT", "ZED"):
            D[f"{ft}.{sp}.Dz"] = V[f"ksi2.{sp}.{ft}.D"] / V[f"ksi2.{sp}.{ft}.D_sig"]; zs.append(abs(D[f"{ft}.{sp}.Dz"]))
            D[f"{ft}.{sp}.twoD"] = V[f"ksi2.{sp}.{ft}.D_sig"] * 2.0
            hs += [V[f"ksi2.{sp}.{ft}.half1.g1m_sig"], V[f"ksi2.{sp}.{ft}.half2.g1m_sig"]]
    D["max_split_z"], D["min_half_sig"], D["max_half_sig"] = max(zs), min(hs), max(hs)
    for sp in ("SKY", "BRIGHT", "ZED"):
        D[f"{sp}.nsum"] = V[f"ksi2.{sp}.n1"] + V[f"ksi2.{sp}.n2"]
    return D


def G_of(F):
    V, D = F["values"], F["derived"]
    return lambda k: float(D[k[2:]]) if k.startswith("d.") else float(V[k])


def fmt(expr, F):
    """Re-format a printed needle from the facts (this file's own formatting)."""
    G = G_of(F)
    env = {"v": lambda k, nd=3: f"{G(k):+.{nd}f}", "n": lambda k, nd=3: f"{G(k):.{nd}f}", "s": lambda k: f"{G(k):+.1f}",
           "a": lambda k: f"{abs(G(k)):.1f}", "i": lambda k: f"{int(round(G(k))):,}",
           "pe": lambda k: f"{G(k):.1e}".split("e")[0], "e": lambda k, nd=4: f"{G(k):.{nd}e}".split("e")[0],
           "t": lambda k: None, "w": lambda k: F["words"][k], "c": lambda k: F["commits"][k]}
    return eval(expr, env)


def tex_of(expr, F, nth):
    """The TeX the build must have written for one placeholder (None: accept any text, for t())."""
    G = G_of(F)
    m = re.match(r"(\w+)\((.*)\)$", expr.strip())
    if expr.strip() == "NTH": return str(nth)
    if expr.strip() == "REFS": return None                 # the reference list is checked by A14
    f, args = m.group(1), eval(f"({m.group(2)},)")
    if f == "t": return None
    if f == "c": return "\\texttt{" + F["commits"][args[0]] + "}"
    if f == "pe":
        m_, e_ = f"{G(args[0]):.1e}".split("e"); return f"{m_}\\times10^{{{int(e_)}}}"
    if f == "e":
        nd = args[1] if len(args) > 1 else 4; m_, e_ = f"{G(args[0]):.{nd}e}".split("e"); return f"{m_}\\times10^{{{int(e_)}}}"
    if f == "x":
        import math; ex = int(round(math.log10(G(args[0])))); return f"10^{{{ex}}}"
    return fmt(expr, F)


SIGMA_OF = [(r"\.D$", ".D_sig"), (r"\.DC$", ".DC_sig"), (r"\.DI$", ".DI_sig"), (r"null\.delta$", "null.sigma"),
            (r"null\.D$", "null.sigma"), (r"(null\.\w+)\.D$", r"\1.sigma"), (r"\.amp$", ".amp_sig"), (r"\.amp$", ".sigma"), (r"bite\.ratio$", "bite.sigma"),
            (r"\.g1m$", ".g1m_sig"), (r"\.in$", ".in_sig"), (r"t0\.Q$", "t0.Q_sig"), (r"\.rsub$", ".rsub_sig")]


def placement_rules(body):
    """A11(b): rules a placeholder's key must obey given its neighbours and its row. Returns a list of violations."""
    bad = []
    for ln, line in enumerate(body.splitlines(), 1):
        keys = [(m.start(), m.group(2), m.group(0)) for m in re.finditer(r"<<(\w+)\('([^']+)'[^>]*\)>>", line)]
        names = [k for _, k, _ in keys]
        for idx, (pos, k, ph) in enumerate(keys):
            # footing twins: an alt key needs its canonical twin earlier in the line (except where the line names alt alone)
            if ".alt." in k and not line.lstrip().startswith("alt &"):
                twin = k.replace(".alt.", ".canonical.")
                if twin in F_ALL and twin not in names[:idx] and "alt footing passes" not in line and "the alt footing" not in line:
                    bad.append(f"l{ln}: {k} without its canonical twin before it")
            # +- pairs: v(K)\pm n(S) needs S to be K's sigma
            if idx + 1 < len(keys) and re.match(r"(\\pm|\\,\$\\pm\$\\,)<<", line[pos + len(ph):pos + len(ph) + 12]):
                s_ = keys[idx + 1][1]
                if not any(re.search(pat, k) and re.sub(pat, rep, k) == s_ for pat, rep in SIGMA_OF):
                    bad.append(f"l{ln}: {k} +- {s_}")
            # (A-1)/sigma brackets: v(K) ($s(K_sig)$)
            if idx + 1 < len(keys) and re.match(r"\$? \(\$<<s\(", line[pos + len(ph):pos + len(ph) + 9]):
                if keys[idx + 1][1] != k + "_sig": bad.append(f"l{ln}: bracket {k} ({keys[idx + 1][1]})")
            # per-bin anchors: "... (bin N)" right after a placeholder
            mb = re.match(r"\s*\(bin (\d)\)", line[pos + len(ph):pos + len(ph) + 10])
            if mb and f"bin{mb.group(1)}." not in k: bad.append(f"l{ln}: {k} before (bin {mb.group(1)})")
        # table rows: the row label fixes the set or split
        if "&" in line and line.rstrip().endswith("\\\\") and "lenses" not in line.split("&")[0]:
            lab = re.sub(r"\\textbf\{|\}", "", line.split("&")[0]).strip()
            for pfx, need in (("W10", ".W10."), ("f20", ".f20."), ("f30", ".f30."), ("HF (", ".HF."), ("M, matched", ".M."),
                              ("C, centrals", ".C."), ("I, passing", ".I."), ("null twin", ".null."), ("sky", ".SKY."),
                              ("brightness", ".BRIGHT."), ("redshift", ".ZED.")):
                if lab.startswith(pfx):
                    for k in names:
                        if k.startswith(("ksi1.", "ksy1.", "ksi2.")) and not k.startswith(("ksi1.n.", "ksy1.n.")) and need not in k:
                            bad.append(f"l{ln}: row '{lab[:14]}' holds {k}")
        if line.startswith("W10 lenses &") or line.startswith("f30 lenses &") or line.startswith("HF lenses"):
            bins = [int(m.group(1)) for k in names for m in [re.search(r"bin(\d)", k)] if m]
            if bins != sorted(bins): bad.append(f"l{ln}: bins out of order {bins}")
    return bad


F_ALL = set()


def json_route(F, js):
    """A12: json-sourced values re-read by this file's own key map (independent of KIL1_sources.py)."""
    V = F["values"]; miss = []
    def get(src, *path):
        x = js[src]
        for p_ in path: x = x[p_]
        return float(x)
    M = {}
    for k in ("W10", "matched_any", "M", "C", "S_sat", "I", "C_vetoed"): M[f"ksi1.n.{k}"] = ("ksi1", "sets", k)
    for ft in FT:
        for st in ("M", "C", "I", "null"):
            M[f"ksi1.{ft}.{st}.g1m"] = ("ksi1", "readings", ft, st, "G1M", "logA"); M[f"ksi1.{ft}.{st}.g1m_sig"] = ("ksi1", "readings", ft, st, "G1M", "nsig")
        for x_, y_ in (("DC", "Delta_C"), ("DI", "Delta_I")):
            M[f"ksi1.{ft}.{x_}"] = ("ksi1", "readings", ft, y_, "G1M"); M[f"ksi1.{ft}.{x_}_sig"] = ("ksi1", "readings", ft, y_, "sigma_G1M")
        M[f"ksi1.{ft}.null.delta"] = ("ksi1", "checks", f"null|{ft}", "delta"); M[f"ksi1.{ft}.null.sigma"] = ("ksi1", "checks", f"null|{ft}", "sigma")
        for r in ("W10", "f20", "f30", "HF"):
            M[f"ksy1.{ft}.{r}.g1m"] = ("ksy1", "T4", ft, r, "grade", "G1M", "logA"); M[f"ksy1.{ft}.{r}.g1m_sig"] = ("ksy1", "T4", ft, r, "grade", "G1M", "nsig")
        for r in ("f20", "f30", "HF"):
            M[f"ksy1.{ft}.{r}.D"] = ("ksy1", "T4", ft, r, "Delta_G1M"); M[f"ksy1.{ft}.{r}.D_sig"] = ("ksy1", "T4", ft, r, "sigma_Delta_G1M")
        for g in ("G100", "G1M", "G3M"):
            M[f"ksy1.{ft}.HFadd.{g}"] = ("ksy1", "T4", ft, "HF", "additive_D2", "grade", g, "logA")
            M[f"ksy1.{ft}.HFadd.{g}_sig"] = ("ksy1", "T4", ft, "HF", "additive_D2", "grade", g, "nsig")
        M[f"ksy1.{ft}.HFadd.chi2"] = ("ksy1", "T4", ft, "HF", "additive_D2", "grade", "chi2")
        M[f"ksy1.{ft}.null.D"] = ("ksy1", "checks", f"null_twin|{ft}", "Delta"); M[f"ksy1.{ft}.null.sigma"] = ("ksy1", "checks", f"null_twin|{ft}", "sigma")
        M[f"ksy1.t2.{ft}.amp"] = ("t2d6", "T2prime", ft, "amp_G1M"); M[f"ksy1.t2.{ft}.sigma"] = ("t2d6", "T2prime", ft, "sigma")
        M[f"ksy1.t2.{ft}.gap"] = ("t2d6", "T2prime", ft, "gap_G1M")
        M[f"ksy1.t2frozen.{ft}.frand"] = ("ksy1", "T2", ft, "f_rand")
        for sp in ("SKY", "BRIGHT", "ZED"):
            for h in ("half1", "half2"):
                M[f"ksi2.{sp}.{ft}.{h}.g1m"] = ("ksi2", "splits", sp, ft, h, "G1M", "logA")
            M[f"ksi2.{sp}.{ft}.D"] = ("ksi2", "splits", sp, ft, "Delta_G1M"); M[f"ksi2.{sp}.{ft}.D_sig"] = ("ksi2", "splits", sp, ft, "sigma_G1M")
    M["ksi1.bite.ratio"], M["ksi1.bite.sigma"] = ("ksi1", "checks", "bite", "ratio"), ("ksi1", "checks", "bite", "sigma")
    for sp in ("SKY", "BRIGHT", "ZED"):
        M[f"ksi2.{sp}.n1"], M[f"ksi2.{sp}.n2"] = ("ksi2", "splits", sp, "n1"), ("ksi2", "splits", sp, "n2")
    for k in ("n_HF", "HF_and_f30", "HF_not_f30", "n_f30"): M[f"count.{k}"] = ("count", k)
    for ft in FT:
        for g in ("G100", "G200", "G300", "G1M", "G3M"):
            M[f"hfg1.{ft}.{g}"] = ("hfg1", "WA", ft, "CENTRAL", g, "logA"); M[f"hfg1.{ft}.{g}_sig"] = ("hfg1", "WA", ft, "CENTRAL", g, "nsig")
        M[f"hfg1.{ft}.chi2"], M[f"hfg1.{ft}.p"] = ("hfg1", "WA", ft, "CENTRAL", "chi2"), ("hfg1", "WA", ft, "CENTRAL", "p")
        for st in ("HF345", "HF460"):
            M[f"hfg1.{ft}.{st}.D"] = ("hfg1", "WB", ft, st, "G1M", "Delta"); M[f"hfg1.{ft}.{st}.D_sig"] = ("hfg1", "WB", ft, st, "G1M", "sigma")
            M[f"hfg1.{ft}.{st}.chi2"] = ("hfg1", "WB", ft, st, "CENTRAL", "chi2")
        for k, kk in (("split.D", "Delta_G1M"), ("split.data", "data_part"), ("split.model", "model_part"),
                      ("a1.G1M.HF", "a1_share_G1M|HF"), ("a1.G1M.W10", "a1_share_G1M|W10"),
                      ("a1.G3M.HF", "a1_share_G3M_additive|HF"), ("a1.G3M.W10", "a1_share_G3M_additive|W10")):
            M[f"hfg1.{ft}.{k}"] = ("hfg1info", "rows", ft, kk)
    for st in ("HF230", "HF345", "HF460"): M[f"hfg1.n.{st}"] = ("hfg1", "checks", "KA_sets", "sizes", st)
    for k, path in M.items():
        try:
            if abs(get(*path) - float(V[k])) > 1e-12 * max(1.0, abs(float(V[k]))): miss.append(k)
        except (KeyError, TypeError):
            miss.append(k + "?")
    return M, miss


def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; V = F["values"]
    F_ALL.clear(); F_ALL.update(V)
    nth = A["lean"].count("\ntheorem ")
    chk("A1 build ends BUILD: FINAL", A["build"].strip().splitlines()[-1] == "BUILD: FINAL")
    fr = A["fresh"]; parts = ("values", "words", "wsrc", "text", "commits", "sources")
    bad = [f"{p}:{k}" for p in parts for k in set(F.get(p, {})) | set(fr.get(p, {})) if F.get(p, {}).get(k) != fr.get(p, {}).get(k)]
    chk("A2 every fact re-read in a fresh process from the sources equals KIL1_facts.json", fr and not bad,
        f"{sum(len(F[p]) for p in parts)} entries; differ {bad[:4]}")
    nc = [k for k in F["sources"] if not (F["sources"][k] == A["disk"].get(k) == A["head"].get(k))]
    chk("A3 each source file's sha256: facts file = disk = committed copy at HEAD", F["sources"] and not nc,
        f"{len(F['sources'])} files; not clean {nc[:4]}")
    miss = [k for k, wv in F["words"].items() if F["wsrc"].get(k) not in A["srctext"] or wv not in A["srctext"][F["wsrc"][k]]]
    chk("A4 every lane word appears verbatim in its lane's file", F["words"] and not miss, f"{len(F['words'])} words; missing {miss[:4]}")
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
    for kind, key, nd, val in re.findall(r"/- printed (\w) (\S+) (\S+) -/ \(([^ ]+) : ℝ\)", A["lean"]):
        expr = {"n": f"n({key!r},{nd})", "a": f"a({key!r})", "s": f"s({key!r})"}[kind]
        if fmt(expr, F) != val: bad7.append(key)
    lines = A["mut"].splitlines()
    starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
    errl = {int(m.group(1)) for m in re.finditer(r"KIL1_MUTATE\.lean:(\d+):\d+: error", A["cm"])}
    hit = sum(any(starts[j] <= e < starts[j + 1] for e in errl) for j in range(len(starts) - 1))
    chk("A7 Lean literals equal facts and printed roundings; certificate compiles (no error, no sorry); mutant fails on every theorem",
        lits and not bad7 and A["c"].strip().endswith("exit 0") and "error" not in A["c"] and "sorry" not in A["c"]
        and not A["cm"].strip().endswith("exit 0") and hit == nth == A["mut"].count("\ntheorem ") and nth > 0,
        f"{len(lits)} fact literals, {nth} theorems, mutant theorems with an error {hit}; bad {bad7[:4]}")
    need1 = ["Information only", "Not blind", "POST HOC", "No registered word and no gate count changes", "FITTED", "never pooled",
             "adopts nothing", F["words"]["ksi1.word.canonical"], F["words"]["ksi1.would.canonical"], F["words"]["ksy1.word.frozen"],
             F["words"]["ksy1.word.T2frozen.canonical"], "recorded departures", "Three readings remain",
             "arXiv version", "the journal text was not read", "not a finding of this note",
             F["words"]["hfg1.word.canonical"], F["words"]["hfg1.word.alt"], F["words"]["hfg1.recommendation"]]
    m8 = [s_ for s_ in need1 if s_ not in A["p1"]]
    chk("A8 page one: banner, frozen words (KSI1, KSY1 code and T2, HFG1), the catalogue authors' own quoted caveat, three readings", not m8, f"missing {m8}")
    words = sorted(set(F["words"].values()) | {norm(f_) for r_ in F.get("references", []) for f_ in r_[2][1:2]} | {norm(F["text"][k_]) for k_ in ("refchk.ack_desi", "refchk.ack_kids")}, key=len, reverse=True)
    def strip(b):
        b = norm(b.replace("--", "\u2013"))
        for wv in words: b = b.replace(wv, " ")
        return b.lower()
    md = A["meta"]["metadata"]
    blobs = {"note prose (tex)": A["tex"], "pdf": A["pdftext"], "meta": md["title"] + " " + md["description"]}
    hits = [f"{k}:{s_}" for k, b in blobs.items() for s_ in FORBID if s_ in strip(b)]
    with zipfile.ZipFile(io.BytesIO(A["zip"])) as z:
        zb = {nm: z.read(nm) for nm in z.namelist()}
    hits += [f"zip:{nm}" for nm, b in zb.items() if b"/" b"Users/" in b]
    chk("A9 no forbidden word in the note's own prose, PDF text or metadata (lane words removed first); no home path in the archive",
        not hits, ", ".join(hits[:5]))
    zman = {nm.split("/", 1)[1]: hashlib.sha256(b).hexdigest() for nm, b in zb.items()}
    cited = A["mani"]["cited_not_archived"]; ctxt = zb.get("KIL1/CITED_NOT_ARCHIVED.txt", b"").decode()
    fb = A["fbmeta"]["metadata"]; rel = {r_["identifier"] for r_ in md.get("related_identifiers", [])}
    owner_pat = re.compile(r"(?:owner typed|owner's typed words in its chat:|relaying the owner's)\s*\"([^\"]{2,120})\"")
    owner_phr = {ph.encode() for r_ in cited for ph in owner_pat.findall(" ".join(open(os.path.join(ROOT, r_), encoding="utf-8").read().split()))}
    leak = [nm for nm, b in zb.items() if any(p_ in b for p_ in owner_phr)]
    chk("A10 archive = manifest; owner-quoting files cited by path and commit, not archived; metadata standalone with FBL1's creators and licence",
        zman == A["mani"]["archived"] and cited and all(f"{r_} @ {h}" in ctxt and r_ not in zman for r_, h in cited.items()) and not leak
        and md["creators"] == fb["creators"] and md["license"] == fb["license"]
        and "not a new version" in A["meta"]["built_from"]["record"] and F["text"]["fbl1.doi"] in rel
        and md["description"].rstrip("</p>").endswith("Adopts nothing.") and md["title"] in A["pdftext"],
        f"{len(zman)} archived, {len(cited)} cited; owner words in archive {leak[:3]}")
    # A11 placement
    pat, segs = "", re.split(r"<<(.+?)>>", A["body"])
    for j, sg in enumerate(segs):
        if j % 2 == 0: pat += re.escape(sg)
        else:
            tx = tex_of(sg, F, nth); pat += "(.*?)" if tx is None else re.escape(tx)
    refill = re.fullmatch(pat, A["tex"], re.S) is not None
    pr = placement_rules(A["body"])
    chk("A11 placement: TeX equals the body re-filled by this file's own formatting; placement rules on the body hold",
        refill and not pr, f"refill {'equal' if refill else 'DIFFERS'}; rule violations {pr[:3]}")
    M, miss12 = json_route(F, A["js"])
    chk("A12 second extraction route: json values re-read by this file's own key map", not miss12, f"{len(M)} values; differ {miss12[:4]}")
    allowed = {re.sub(r"^[+-]", "", nd) for _, nd in F["printed"] + F.get("printed_meta", []) if nd}
    textnums = set(re.findall(r"\d+(?:\.\d+)?", " ".join(F["text"].values())))
    pt = re.sub(r"×\s?10\s?-?\d+", "×10^e", pt)                       # powers of ten: 10^10 extracts as "1010"
    decs = set(re.findall(r"(?<![\w.])\d+\.\d+(?![\w])", pt))
    ints = set(re.findall(r"(?<![\w.,])(\d{1,3}(?:,\d{3})+|\d{3,})(?![\w.,]\d|[\w])", pt))
    sd = sorted(d_ for d_ in decs if d_ not in allowed and d_ not in TYPED_DEC and d_ not in textnums)
    si = sorted(i_ for i_ in ints if i_ not in allowed and i_ not in TYPED_INT and i_ not in textnums)
    chk("A13 every decimal and every 3+ digit integer in the PDF text is a printed needle, a fact text, or on the typed list",
        not sd and not si, f"{len(decs)} decimals, {len(ints)} integers; stray {sd[:4]} {si[:4]}")
    cit = " ".join(A["cite"].replace("`", "").split()); rck = " ".join(A["refchk"].replace("`", "").split())
    def norm_f(x): return " ".join(x.replace("`", "").split())
    bad14 = []
    k1 = rck[rck.index("## Kit 1: KIL1"):rck.index("## Kit 2: OORT1E")]
    two = re.search(r"fully matched on a second page \*\*\d+\*\* \(([0-9, ]+);", k1).group(1).replace(" ", "").split(",")
    refs = F.get("references", [])
    for idx, ref in enumerate(refs):
        eid, st, fields, label = (ref + [None])[:4] if len(ref) < 4 else ref
        num = str(idx + 1)
        real = F["text"].get(f"cite.{eid}.status")
        if st != real or real not in ("READ ON THE PAGE", "PARTLY READ") or (real == "PARTLY READ" and eid != "E12"): bad14.append(f"{eid}:{st}")
        for f_ in fields:
            core = re.sub(r"^(doi:|arXiv:|made by )", "", f_).replace(" et al.", "")
            pieces = [core]
            if eid == "E12" and ", article " in core: pieces = core.split(", article ")
            if eid == "E11" and core.endswith(")") and " (" in core: pieces = [core[:core.rindex(" (")], core[core.rindex(" (") + 2:-1]]
            for pc in pieces:
                if norm_f(pc) not in cit and norm_f(pc) not in rck: bad14.append(f"{eid}:{pc[:30]}")
        if eid == "E12" and not any(", article " in f_ for f_ in fields if "253" in f_ and "now seen on two pages: 253" in k1): bad14.append("E12 article not two-page")
        want = ("read on two pages; title as in the DOI record" if eid == "E4" else "read on two pages" if num in two
                else "read on two pages, DOI on one page" if "(10: the only page re-read; " + num + ": the DOI field only)" in k1
                else "read on one page" if "(" + num + ": the only page re-read;" in k1 else None)
        if label != want: bad14.append(f"{num} label {label!r} != {want!r}")
        if norm(f"[{label}]") not in pt: bad14.append(f"{num} label not in PDF")
    for ref in refs:
        t0 = ref[2][1] if len(ref[2]) > 1 else ref[2][0]
        if norm(norm_f(t0).split(",")[0])[:30] not in pt.replace("--", "-"): bad14.append(f"{ref[0]} not in PDF")
    chk("A14 references: only READ ON THE PAGE entries (E12 PARTLY READ); every printed field in CITATIONS.md or REFCHECK.md; one-page / two-page labels as REFCHECK.md's kit-1 table gives them",
        refs and not bad14, f"{len(refs)} references; bad {bad14[:4]}")
    bad15 = []
    for key, head in (("refchk.ack_desi", "### C1. DESI required acknowledgement"), ("refchk.ack_kids", "### C2. KiDS required acknowledgement")):
        sub = A["refchk"][A["refchk"].index(head):]
        q = []; started = False
        for ln in sub.splitlines()[1:]:
            if ln.startswith("> "): q.append(ln[2:]); started = True
            elif started: break
        own = " ".join(" ".join(q).split())
        if F["text"][key] != own: bad15.append(f"{key} differs from REFCHECK.md")
        if norm(own) not in pt: bad15.append(f"{key} not verbatim in the PDF")
    chk("A15 acknowledgements: DESI and KiDS texts equal REFCHECK.md's quotations and appear verbatim in the PDF text",
        not bad15, ", ".join(bad15))
    return out


def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {nm}" + (f"  ({m})" if m else "") for nm, ok, m in res]
    npass = sum(ok for _, ok, _ in res)
    return lines, npass == len(res), f"{tag}: {'PASS' if npass == len(res) else 'FAIL'} ({npass} of {len(res)} checks pass)"


if __name__ == "__main__":
    A = load()
    if "--twin" not in sys.argv:
        lines, ok, last = report(audit(A), "AUDIT")
        txt = "\n".join(["KIL1 deposit audit (DRAFT, NOT PUBLISHED)"] + lines + [last]); print(txt)
        open(os.path.join(HERE, "KIL1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
    TW = []
    B = copy.deepcopy(A); B["F"]["values"]["ksi1.n.C_vetoed"] += 1; TW.append(("T-a one number changed (C_vetoed + 1 in the facts)", B))
    B = copy.deepcopy(A); B["F"]["words"]["ksi1.word.canonical"] = "NO POWER"; TW.append(("T-b one word changed (KSI1 canonical NO VERDICT -> NO POWER)", B))
    signed = [nd for ex, nd in A["F"]["printed"] if nd and ex.startswith("v(") and A["pdftext"].count(nd) == 1]
    tgt = signed[0]; flip = ("-" if tgt[0] == "+" else "+") + tgt[1:]
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace(tgt, flip); TW.append((f"T-c one sign flipped in the PDF text ({tgt} -> {flip})", B))
    k0 = sorted(A["F"]["sources"])[0]; B = copy.deepcopy(A); B["F"]["sources"][k0] = "0" * 64; TW.append((f"T-d one source hash changed ({os.path.basename(k0)})", B))
    B = copy.deepcopy(A); B["tex"] += "\nThis confirms the leakage.\n"; TW.append(("T-e a forbidden word in the note's prose", B))
    B = copy.deepcopy(A); B["lean"] = re.sub(r"(/- fact ksi1\.n\.I -/ \()([^ ]+)", lambda m: m.group(1) + "5417.0", B["lean"], count=1); TW.append(("T-f a Lean literal moved off its fact", B))
    B = copy.deepcopy(A)
    for X in (B["F"], B["fresh"]): X["values"]["ksi1.canonical.DC"] = X["values"]["ksi1.alt.DC"]
    TW.append(("T-g a value read from the wrong json key (facts and fresh re-read agree)", B))
    B = copy.deepcopy(A)
    a_, b_ = "1.24\\,$\\pm$\\,0.11", "1.04\\,$\\pm$\\,0.05"
    B["tex"] = B["tex"].replace(a_, "@@").replace(b_, a_).replace("@@", b_); TW.append(("T-h two values swapped in the TeX (bins 3 and 4, inner ratio)", B))
    B = copy.deepcopy(A); B["body"] = B["body"].replace("$<<v('ksy1.canonical.HF.D')>>\\pm<<n('ksy1.canonical.HF.D_sig')>>$ / $<<v('ksy1.alt.HF.D')>>",
                                                       "$<<v('ksy1.alt.HF.D')>>\\pm<<n('ksy1.canonical.HF.D_sig')>>$ / $<<v('ksy1.alt.HF.D')>>", 1)
    TW.append(("T-i a wrong-footing placeholder in the body (alt value in the canonical slot)", B))
    B = copy.deepcopy(A); B["pdftext"] += " of 12,345 lenses"; TW.append(("T-j a stray integer in the PDF text", B))
    B = copy.deepcopy(A)
    for X in (B["F"], B["fresh"]): X["values"]["hfg1.canonical.split.data"] = X["values"]["hfg1.canonical.split.model"]
    TW.append(("T-k an HFG1 value read from the wrong key (facts and fresh re-read agree)", B))
    B = copy.deepcopy(A); B["F"]["references"][-1][2][2] = B["F"]["references"][-1][2][2].replace("article 253", "article 254")
    TW.append(("T-l a reference field neither look-up saw (Hahn et al. 2023 article 254)", B))
    B = copy.deepcopy(A); B["F"]["references"].append(["E15", "PARTLY READ", ["Jeremy L. Tinker"], "read on two pages"]); TW.append(("T-m a PARTLY READ entry printed as a reference", B))
    B = copy.deepcopy(A); B["pdftext"] = B["pdftext"].replace("Contract No. AST-0950945", "Contract No. AST-0950954"); TW.append(("T-n one character of the DESI acknowledgement changed in the PDF", B))
    B = copy.deepcopy(A); B["F"]["references"][9][3] = "read on two pages"; TW.append(("T-o a one-page reference labelled as read on two pages", B))
    out = ["KIL1 deposit audit twins (DRAFT, NOT PUBLISHED)"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r_[0].split(" ")[0] for r_ in res if not r_[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
    open(os.path.join(HERE, "KIL1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
