#!/usr/bin/env python3
"""KIL1 deposit kit (DRAFT, NOT PUBLISHED), step 2: audit; with --twin, the planted errors that must make it fail.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py         -> KIL1_audit.out
  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_audit.py --twin  -> KIL1_audit_MUTATE.out

Checks (FROZEN_CRITERIA.md section 4): A1 build FINAL; A2 facts re-read in a fresh process equal KIL1_facts.json; A3 each
source's sha256 on disk = facts file = committed copy at HEAD; A4 every lane word appears verbatim in its lane file; A5
every derived value recomputes (this file's own code, not the build's); A6 every printed needle re-formats from the facts
and appears in the PDF text, and every decimal in the PDF text is a printed needle or appears in a source file; A7 Lean
literals equal their facts / printed roundings, certificate compiles, mutant fails on every theorem; A8 page one carries
the banner and the frozen words; A9 no forbidden word in the note's own prose, PDF text or metadata (lane words removed
first); A10 archive = manifest, metadata a new standalone record with FBL1's creators and licence.
Twins: a number changed, a word changed, a sign flipped in the PDF text, a source hash changed, a forbidden word in the
prose, a Lean literal moved: each must fail at least one check. Nothing is deposited; Zenodo is never contacted.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, hashlib, io, json, math, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PDF = "KIL1_kids_isolation_leakage_2026.pdf"; TEX = PDF.replace(".pdf", ".tex"); ZIP = "KIL1_archive_2026.zip"
FBL1_META = "closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.zenodo.json"
KIT_DIR = os.path.relpath(HERE, ROOT) + "/"
FT = ("canonical", "alt")
FORBID = ("/" "users/", "cold dark matter", "cdm-like", "confirm", "support", "rules out", "ruled out", "rule out",
          "closes", "closed", "close the", "proves", "proven", "prove ", "favour", "favor", "we adopt", "is adopted here")


def head_sha(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return hashlib.sha256(r.stdout).hexdigest() if r.returncode == 0 else None


def norm(s):
    return " ".join(s.replace("−", "-").replace("–", "-").split())


def load():
    import fitz
    d = fitz.open(os.path.join(HERE, PDF))
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "KIL1_sources.py")], capture_output=True, text=True, cwd=ROOT)
    fresh = json.loads(r.stdout) if r.returncode == 0 else {}
    F = json.load(open(os.path.join(HERE, "KIL1_facts.json")))
    man = json.load(open(os.path.join(HERE, "KIL1_archive_manifest.json")))
    srcs = sorted(set(F["sources"]) | {k for k in man if not k.startswith(KIT_DIR)})
    return dict(F=F, fresh=fresh,
                lean=open(os.path.join(HERE, "KIL1.lean")).read(), mut=open(os.path.join(HERE, "KIL1_MUTATE.lean")).read(),
                c=open(os.path.join(HERE, "compile.txt")).read(), cm=open(os.path.join(HERE, "compile_MUTATE.txt")).read(),
                tex=open(os.path.join(HERE, TEX)).read(), body=open(os.path.join(HERE, "KIL1_note_body.tex")).read(),
                p1=norm(d[0].get_text()), pdftext=norm(" ".join(p.get_text() for p in d)),
                meta=json.load(open(os.path.join(HERE, "KIL1.zenodo.json"))), fbmeta=json.load(open(os.path.join(ROOT, FBL1_META))),
                build=open(os.path.join(HERE, "KIL1_build.out")).read(), man=man,
                head={k: head_sha(k) for k in srcs},
                disk={k: hashlib.sha256(open(os.path.join(ROOT, k), "rb").read()).hexdigest() for k in srcs},
                srctext={k: open(os.path.join(ROOT, k), encoding="utf-8").read() for k in srcs},
                zip=open(os.path.join(HERE, ZIP), "rb").read())


def recompute(V):
    """Independent re-implementation of the derived arithmetic (FROZEN_CRITERIA.md section 3)."""
    D = {}
    C, Cv, I = V["ksi1.n.C"], V["ksi1.n.C_vetoed"], V["ksi1.n.I"]
    D["pct_vetoed"] = Cv / C * 100.0
    D["pct_hosted"] = (V["ksy1.n.W10"] - V["ksy1.n.HF"]) / V["ksy1.n.W10"] * 100.0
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
        for r in ("f20", "f30", "HF"):
            D[f"{ft}.{r}.Dz"] = V[f"ksy1.{ft}.{r}.D"] / V[f"ksy1.{ft}.{r}.D_sig"]
        D[f"{ft}.t2bound"] = V[f"ksy1.t2.{ft}.sigma"] * 2.0 / V[f"ksy1.t2.{ft}.gap"]
        for sp in ("SKY", "BRIGHT", "ZED"):
            D[f"{ft}.{sp}.Dz"] = V[f"ksi2.{sp}.{ft}.D"] / V[f"ksi2.{sp}.{ft}.D_sig"]; zs.append(abs(D[f"{ft}.{sp}.Dz"]))
            hs += [V[f"ksi2.{sp}.{ft}.half1.g1m_sig"], V[f"ksi2.{sp}.{ft}.half2.g1m_sig"]]
    D["max_split_z"], D["min_half_sig"], D["max_half_sig"] = max(zs), min(hs), max(hs)
    for sp in ("SKY", "BRIGHT", "ZED"):
        D[f"{sp}.nsum"] = V[f"ksi2.{sp}.n1"] + V[f"ksi2.{sp}.n2"]
    return D


def fmt(expr, F):
    """Re-format a printed needle from the facts (this file's own formatting)."""
    V, D = F["values"], F["derived"]
    G = lambda k: float(D[k[2:]]) if k.startswith("d.") else float(V[k])
    env = {"v": lambda k, nd=3: f"{G(k):+.{nd}f}", "n": lambda k, nd=3: f"{G(k):.{nd}f}", "s": lambda k: f"{G(k):+.1f}",
           "a": lambda k: f"{abs(G(k)):.1f}", "i": lambda k: f"{int(round(G(k))):,}",
           "pe": lambda k: f"{G(k):.1e}".split("e")[0], "e": lambda k: f"{G(k):.4e}".split("e")[0],
           "t": lambda k: None, "w": lambda k: F["words"][k], "c": lambda k: F["commits"][k]}
    return eval(expr, env)


def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; V = F["values"]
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
    allowed = {re.sub(r"^[+-]", "", nd) for _, nd in F["printed"] + F.get("printed_meta", []) if nd}
    alltxt = " ".join(A["srctext"].values())
    stray = sorted({d_ for d_ in re.findall(r"\d+\.\d+", pt) if d_ not in allowed and not any(d_ in a for a in allowed) and d_ not in alltxt})
    chk("A6 printed needles re-format from the facts and appear in the PDF; no stray decimal in the PDF",
        not badf and not absent and not stray, f"{len(F['printed'])} needles; off {badf[:3]}; absent {absent[:3]}; stray {stray[:5]}")
    lits = re.findall(r"/- fact ([^ ]+) -/ \(([^ ]+) : ℝ\)", A["lean"])
    bad7 = [k for k, val in lits if k not in V or abs(float(val) - float(V[k])) > 1e-12 * max(1.0, abs(float(V[k])))]
    for kind, key, nd, val in re.findall(r"/- printed (\w) (\S+) (\S+) -/ \(([^ ]+) : ℝ\)", A["lean"]):
        expr = {"n": f"n({key!r},{nd})", "a": f"a({key!r})", "s": f"s({key!r})"}[kind]
        if fmt(expr, F) != val: bad7.append(key)
    nth = A["lean"].count("\ntheorem "); lines = A["mut"].splitlines()
    starts = [k + 1 for k, l in enumerate(lines) if l.startswith("theorem ")] + [len(lines) + 1]
    errl = {int(m.group(1)) for m in re.finditer(r"KIL1_MUTATE\.lean:(\d+):\d+: error", A["cm"])}
    hit = sum(any(starts[j] <= e < starts[j + 1] for e in errl) for j in range(len(starts) - 1))
    chk("A7 Lean literals equal facts and printed roundings; certificate compiles (no error, no sorry); mutant fails on every theorem",
        lits and not bad7 and A["c"].strip().endswith("exit 0") and "error" not in A["c"] and "sorry" not in A["c"]
        and not A["cm"].strip().endswith("exit 0") and hit == nth == A["mut"].count("\ntheorem ") and nth > 0,
        f"{len(lits)} fact literals, {nth} theorems, mutant theorems with an error {hit}; bad {bad7[:4]}")
    need1 = ["Information only", "Not blind", "POST HOC", "No registered word and no gate count changes", "FITTED", "never pooled",
             "adopts nothing", F["words"]["ksi1.word.canonical"], F["words"]["ksi1.would.canonical"], F["words"]["ksy1.word.frozen"],
             F["words"]["ksy1.word.T4.canonical"], "recorded departures", "Two accounts remain at equal strength"]
    m8 = [s_ for s_ in need1 if s_ not in A["p1"]]
    chk("A8 page one: banner, KSI1's words, KSY1's frozen word and T4 word, the two accounts", not m8, f"missing {m8}")
    words = sorted(set(F["words"].values()), key=len, reverse=True)
    def strip(b):
        b = norm(b)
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
    fb = A["fbmeta"]["metadata"]
    rel = {r_["identifier"] for r_ in md.get("related_identifiers", [])}
    chk("A10 archive = manifest; metadata: new standalone record, FBL1's creators and licence, FBL1 related, ends Adopts nothing",
        zman == A["man"] and md["creators"] == fb["creators"] and md["license"] == fb["license"]
        and "not a new version" in A["meta"]["built_from"]["record"] and F["text"]["fbl1.doi"] in rel
        and md["description"].rstrip("</p>").endswith("Adopts nothing.") and md["title"] in A["pdftext"],
        f"{len(zman)} archived files")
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
    out = ["KIL1 deposit audit twins (DRAFT, NOT PUBLISHED)"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r_[0].split(" ")[0] for r_ in res if not r_[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite"); print("\n".join(out))
    open(os.path.join(HERE, "KIL1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if nb == len(TW) else 1)
