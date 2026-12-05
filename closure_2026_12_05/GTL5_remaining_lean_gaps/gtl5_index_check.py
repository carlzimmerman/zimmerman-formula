#!/usr/bin/env python3
"""GTL5: check GTL5_INDEX.md.

(1) every `KEY:name` theorem exists as a theorem / lemma in that file; (2) every twin exists in its twin file;
(3) every file in the index compiles today: certificate, cited and PROPOSED files with exit 0, no sorry, standard
axioms where #print axioms is present; twin files exit non-zero with an error inside each named twin's declaration;
(4) the index's table words equal TABLE.md's word column at the pin, and the decision words equal the G8 package;
(5) every row and footing appears exactly once; (6) counts by status per footing, and gate counts (by decision).
--mutate: the same checks on a planted-error copy of the index (no recompile; the compile results are reused).

A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.

    python3 -I gtl5_index_check.py            -> gtl5_index_check.out, compile/*.out   (exit 0 iff INDEX CHECK PASSES)
    python3 -I gtl5_index_check.py --mutate   -> gtl5_index_check_MUTATE.out           (exit 0 iff every plant is caught)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import time

PIN = "16c4c513617bf6edf68961d8c529e1cccdecbcfe"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
PROJ = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
TABLE = "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md"
DEC = "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md"
STD = {"propext", "Classical.choice", "Quot.sound"}
CACHE = os.path.join(HERE, "compile", "results.json")
MUT = "--mutate" in sys.argv
ROWS = ["G0", "G0a", "G0b", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G8a", "G8b", "G8c", "G9", "G10", "G10a",
        "G10b", "G10c", "G10d", "G11", "G11a", "G11b", "G11c", "G12", "G13", "G13a", "G13b", "G13c", "G13d", "G14",
        "G15", "R25", "R21", "R36", "RKZ"]
GATES = ["G%d" % i for i in range(16)]
STATUSES = ["NOT CERTIFIED", "WAITS ON AN OWNER LINE", "CITED", "CERTIFIED UNDER STATED HYPOTHESES", "CERTIFIED"]
DECL = re.compile(r"^(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+)?(theorem|lemma)\s+([A-Za-z0-9_'.]+)", re.M)
BOUND = re.compile(r"^(?:/--|/-!|theorem |lemma |def |inductive |structure |instance |noncomputable |#print|#eval|"
                   r"#check|end |namespace |section |open |abbrev |@\[|example )")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def parse_index(text):
    files, rows = {}, []
    for ln in text.split("\n"):
        if not ln.startswith("| "):
            continue
        cells = [c.strip() for c in ln.strip().strip("|").split(" | ")]
        if len(cells) == 3 and cells[1].startswith("`"):
            files[cells[0]] = (cells[1].strip("`"), cells[2])
        elif len(cells) == 8 and cells[1] in ("canonical", "alt"):
            th = re.findall(r"`([A-Za-z0-9]+):([A-Za-z0-9_'.]+)`", cells[5])
            tw = re.findall(r"`([A-Za-z0-9]+):([A-Za-z0-9_'.]+)`", cells[6])
            rows.append(dict(row=cells[0], footing=cells[1], table=cells[2], decision=cells[3], status=cells[4],
                             theorems=th, twins=tw, note=cells[7]))
    return files, rows


def decl_ranges(text):
    lines = text.split("\n")
    starts = [i for i, l in enumerate(lines) if BOUND.match(l)]
    out = {}
    for m in DECL.finditer(text):
        i = text[:m.start()].count("\n")
        nxt = [s for s in starts if s > i]
        end = (nxt[0] - 1) if nxt else len(lines) - 1
        j = i
        out.setdefault(m.group(2), []).append((j + 1, end + 1))
    return out


def table_words():
    t = subprocess.check_output(["git", "show", "%s:%s" % (PIN, TABLE)], cwd=ROOT).decode()
    W = {}
    for ln in t.split("\n"):
        if not ln.startswith("| ") or ln.startswith("| id ") or ln.startswith("|---"):
            continue
        cells = [c.strip() for c in ln.replace("\\|", "/").strip().strip("|").split(" | ")]
        if len(cells) < 4:
            continue
        rid = cells[0].strip("*")
        if rid not in ROWS:
            continue
        foot = cells[2]
        word = cells[3].strip("*")
        for f in (("canonical", "alt") if foot == "both" else (foot,)):
            W[(rid, f)] = word
    return W


def decision_ok():
    d = subprocess.check_output(["git", "show", "%s:%s" % (PIN, DEC)], cwd=ROOT).decode()
    need = ["Graded by criterion B, one global time with no closed signal loops: **PASSES**",
            "Criterion A, the light cone, reads **FAILS** for form B",
            "**PASSES, with limits.**", "G8 reads PASSES",
            "Counts on both footings become 10 PASSES"]
    return [n for n in need if n not in d]


def mem_ok():
    for _ in range(60):
        o = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().split("\n")[-1]
        m = re.search(r"(\d+)%", o)
        if m and int(m.group(1)) >= 20:
            return o
        time.sleep(30)
    return None


def compile_all(files):
    os.makedirs(os.path.join(HERE, "compile"), exist_ok=True)
    res = {}
    for key, (path, role) in files.items():
        full = os.path.join(ROOT, path)
        b = open(full, "rb").read()
        try:
            pinb = subprocess.check_output(["git", "show", "%s:%s" % (PIN, path)], cwd=ROOT, stderr=subprocess.DEVNULL)
            atpin = "yes" if pinb == b else "no (changed after the pin)"
        except subprocess.CalledProcessError:
            atpin = "new after the pin"
        m = mem_ok()
        t0 = time.time()
        p = subprocess.run(["caffeinate", "-i", "nice", "-n", "17", "lake", "env", "lean",
                            os.path.relpath(full, PROJ)], cwd=PROJ, capture_output=True, text=True)
        out = p.stdout + p.stderr
        open(os.path.join(HERE, "compile", key + ".out"), "w").write(
            "%s  %s\nmemory before: %s\nexit %d, %.0f s\n%s" % (sha(b), path, m, p.returncode, time.time() - t0, out))
        errs = [int(x) for x in re.findall(r"^[^\n:]*\.lean:(\d+):\d+: error", out, re.M)]
        axioms = set()
        for a in re.findall(r"depends on axioms: \[([^\]]*)\]", out):
            axioms |= {x.strip() for x in a.split(",") if x.strip()}
        res[key] = dict(path=path, role=role, sha256=sha(b), at_pin=atpin, exit=p.returncode, error_lines=errs,
                        sorry=("declaration uses 'sorry'" in out), axioms=sorted(axioms),
                        nonstd=sorted(axioms - STD), seconds=round(time.time() - t0))
        print("compiled %-9s exit %d  %3ds  %s" % (key, p.returncode, res[key]["seconds"], path), flush=True)
    json.dump(res, open(CACHE, "w"), indent=1)
    return res


def check(text, comp):
    errs = []
    files, rows = parse_index(text)
    seen = {}
    for r in rows:
        k = (r["row"], r["footing"])
        seen[k] = seen.get(k, 0) + 1
    for rid in ROWS:
        for f in ("canonical", "alt"):
            if seen.get((rid, f), 0) != 1:
                errs.append("(5) row %s %s appears %d times" % (rid, f, seen.get((rid, f), 0)))
    for k in seen:
        if k[0] not in ROWS:
            errs.append("(5) unknown row %s" % (k,))
    W = table_words()
    for r in rows:
        tw = W.get((r["row"], r["footing"]))
        if tw != r["table"]:
            errs.append("(4) %s %s: index word %r, TABLE.md %r" % (r["row"], r["footing"], r["table"], tw))
        if r["row"] in ("G8", "G8b", "G8c"):
            if not r["decision"].startswith("PASSES"):
                errs.append("(4) %s %s: decision word %r" % (r["row"], r["footing"], r["decision"]))
            if r["row"] in ("G8", "G8c") and "criterion A (light cone) FAILS beside it" not in r["decision"]:
                errs.append("(4) %s %s: criterion A's FAILS not printed beside" % (r["row"], r["footing"]))
            if r["row"] in ("G8", "G8c") and "chosen after grading" not in r["decision"]:
                errs.append("(4) %s %s: 'chosen after grading' missing" % (r["row"], r["footing"]))
        elif r["decision"] != "-":
            errs.append("(4) %s %s: a decision word where none was decided" % (r["row"], r["footing"]))
        if r["status"] not in STATUSES:
            errs.append("status %r of %s %s is not a status" % (r["status"], r["row"], r["footing"]))
        if r["status"] in ("CERTIFIED", "CERTIFIED UNDER STATED HYPOTHESES", "CITED"):
            real = [k for k, _ in r["theorems"] if k in files and "PROPOSED" not in files[k][1]]
            if not real:
                errs.append("%s %s: status %s rests only on PROPOSED files" % (r["row"], r["footing"], r["status"]))
        if r["status"] in ("WAITS ON AN OWNER LINE", "NOT CERTIFIED") and not r["note"]:
            errs.append("%s %s: no reason given" % (r["row"], r["footing"]))
        if not r["theorems"] or not r["twins"]:
            errs.append("%s %s: no theorem or no twin named" % (r["row"], r["footing"]))
    miss = decision_ok()
    errs += ["(4) decision file lacks %r" % m for m in miss]
    texts, ranges = {}, {}
    for key, (path, role) in files.items():
        texts[key] = open(os.path.join(ROOT, path)).read()
        ranges[key] = decl_ranges(texts[key])
    for r in rows:
        for kind, lst in (("theorem", r["theorems"]), ("twin", r["twins"])):
            for key, name in lst:
                if key not in files:
                    errs.append("(1) %s %s: unknown file key %s" % (r["row"], r["footing"], key))
                    continue
                if name not in ranges[key]:
                    errs.append("(%d) %s %s: %s %s not found in %s" % (1 if kind == "theorem" else 2, r["row"],
                                r["footing"], kind, name, files[key][0]))
                    continue
                c = comp.get(key)
                if c is None:
                    errs.append("(3) %s not compiled" % key)
                    continue
                if kind == "theorem":
                    if c["exit"] != 0 or c["sorry"] or c["nonstd"]:
                        errs.append("(3) %s:%s: file does not compile clean (exit %d, sorry %s, axioms %s)" %
                                    (key, name, c["exit"], c["sorry"], c["nonstd"]))
                    if files[key][1] == "twins":
                        errs.append("(1) %s:%s is named as a theorem but sits in a twin file" % (key, name))
                else:
                    if c["exit"] == 0:
                        errs.append("(3) twin file %s compiles (exit 0)" % key)
                    rg = ranges[key][name]
                    if not any(a <= e <= b for (a, b) in rg for e in c["error_lines"]):
                        errs.append("(3) twin %s:%s: no compiler error inside its declaration %s" % (key, name, rg))
    if "GTL5M" in comp and "GTL5M" in ranges:   # this lane's twin file: every TWIN_ fails inside itself, no stray error
        rg5 = {n: v for n, v in ranges["GTL5M"].items() if n.startswith("TWIN_")}
        el = comp["GTL5M"]["error_lines"]
        for n, rg in rg5.items():
            if not any(a <= e <= b for (a, b) in rg for e in el):
                errs.append("(3) GTL5 twin %s does not fail inside itself" % n)
        stray = [e for e in el if not any(a <= e <= b for v in rg5.values() for (a, b) in v)]
        if stray:
            errs.append("(3) GTL5_MUTATE.lean: errors outside any twin at lines %s" % stray)
        if set(n[5:] for n in rg5) != set(n for n in ranges["GTL5"] if not n.startswith("TWIN_")):
            errs.append("(3) GTL5 twins and GTL5 theorems do not match one to one")
    for key, c in comp.items():
        if key in files and files[key][1] != "twins" and (c["exit"] != 0 or c["sorry"] or c["nonstd"]):
            errs.append("(3) %s does not compile clean" % key)
    cnt = {f: {s: [] for s in STATUSES} for f in ("canonical", "alt")}
    gate = {f: {} for f in ("canonical", "alt")}
    for r in rows:
        if r["status"] in STATUSES:
            cnt[r["footing"]][r["status"]].append(r["row"])
        if r["row"] in GATES:
            w = r["decision"].split(";")[0].split(",")[0].strip() if r["decision"] != "-" else r["table"]
            w = "PASSES" if w.startswith("PASSES") else w
            gate[r["footing"]][w] = gate[r["footing"]].get(w, 0) + 1
    for f in ("canonical", "alt"):
        g = gate[f]
        if (g.get("PASSES", 0), g.get("FAILS", 0), g.get("NOT DECIDED", 0)) != (10, 5, 1):
            errs.append("(6) %s gate counts by decision %s, not 10 / 5 / 1" % (f, g))
    return errs, cnt, gate, files, rows


if __name__ == "__main__":
    text = open(os.path.join(HERE, "GTL5_INDEX.md")).read()
    files, _ = parse_index(text)
    if MUT:
        comp = json.load(open(CACHE))
        plants = [
            ("wrong theorem name (GTL4:R36_canonical -> R36_canonicall)", text.replace("`GTL4:R36_canonical`", "`GTL4:R36_canonicall`", 1)),
            ("wrong word (G13a canonical read as NOT DECIDED)", text.replace("| G13a | canonical | FAILS |", "| G13a | canonical | NOT DECIDED |", 1)),
            ("missing row (RKZ alt deleted)", "\n".join(l for l in text.split("\n") if not l.startswith("| RKZ | alt |"))),
            ("criterion A dropped beside G8c (alt)", re.sub(r"(\| G8c \| alt \| FAILS \| )PASSES by criterion B; [^|]*\|", r"\1PASSES by criterion B |", text, 1)),
            ("a twin that compiles named (GTL5M:TWIN_R36_row_alt -> GTL5:R36_row_alt as twin)", text.replace("`GTL5M:TWIN_R36_row_alt`", "`GTL5:R36_row_alt`", 1)),
        ]
        lines = ["GTL5 index check, MUTATE (planted errors in a copy of the index; compile results reused).",
                 "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.", ""]
        caught = 0
        for desc, t in plants:
            e, *_ = check(t, comp)
            ok = bool(e) and t != text
            caught += ok
            lines.append("%-80s -> %s (%d error%s)" % (desc, "CAUGHT" if ok else "MISSED", len(e), "" if len(e) == 1 else "s"))
            lines += ["    " + x for x in e[:3]]
        lines.append("%d of %d plants caught -> %s" % (caught, len(plants), "MUTATE CHECK PASSES" if caught == len(plants) else "MUTATE CHECK FAILS"))
        open(os.path.join(HERE, "gtl5_index_check_MUTATE.out"), "w").write("\n".join(lines) + "\n")
        print("\n".join(lines))
        sys.exit(0 if caught == len(plants) else 1)
    comp = compile_all(files)
    errs, cnt, gate, files, rows = check(text, comp)
    L = ["GTL5 index check. A certificate checks the step from the quoted numbers to the word, not the numbers.",
         "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.",
         "Pin %s. Toolchain: %s" % (PIN[:10], open(os.path.join(PROJ, "lean-toolchain")).read().strip()), "",
         "Files compiled today (sha256, bytes at the pin, exit, seconds, non-standard axioms):"]
    for k, c in comp.items():
        L.append("  %-9s %s  %-28s exit %d  %4ds  sorry %-5s nonstd %s  %s  [%s]" % (
            k, c["sha256"][:16], c["at_pin"], c["exit"], c["seconds"], c["sorry"], c["nonstd"] or "none", c["path"], c["role"]))
    nth = sum(len(r["theorems"]) for r in rows)
    ntw = sum(len(r["twins"]) for r in rows)
    L += ["", "Index lines: %d; theorem references: %d; twin references: %d" % (len(rows), nth, ntw), ""]
    for f in ("canonical", "alt"):
        L.append("Status counts, %s (36 rows):" % f)
        for s in STATUSES[::-1]:
            L.append("  %-36s %2d  %s" % (s, len(cnt[f][s]), ", ".join(cnt[f][s])))
        L.append("  gate words (16 gates, by decision): %s" % gate[f])
        L.append("")
    L += ["ERROR " + e for e in errs]
    L.append("INDEX CHECK PASSES" if not errs else "INDEX CHECK FAILS (%d errors)" % len(errs))
    open(os.path.join(HERE, "gtl5_index_check.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))
    sys.exit(1 if errs else 0)
