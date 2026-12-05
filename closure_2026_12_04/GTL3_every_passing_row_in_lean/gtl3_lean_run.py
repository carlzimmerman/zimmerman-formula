#!/usr/bin/env python3
"""GTL3 Lean runs: compile GTL3.lean, GTL3_PROPOSED.lean (each must compile, no sorry, standard axioms only), their
_MUTATE files (every twin must fail, each error inside a twin), and the cited SV2_causality.lean /
SV2_causality_MUTATE.lean unchanged (bytes equal to the pin). One Lean process at a time, nice 15, after checking that
swap use is under 3,000 M. The Lean project is never edited.

    python3 gtl3_lean_run.py     # writes lean_run.txt, gtl3_twins.out, gtl3_twins.json
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import time

PIN = "21f11e37cc"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
PROJ = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
REL = "../../closure_2026_12_04/GTL3_every_passing_row_in_lean/"
LOG = []
STD = {"propext", "Classical.choice", "Quot.sound"}


def log(s=""):
    print(s, flush=True)
    LOG.append(str(s))


def swap_used_mb():
    s = subprocess.check_output(["sysctl", "-n", "vm.swapusage"]).decode()
    m = re.search(r"used = ([0-9.]+)M", s)
    return float(m.group(1)) if m else 0.0


def free_mb():
    s = subprocess.check_output(["vm_stat"]).decode()
    page = int(re.search(r"page size of (\d+) bytes", s).group(1))
    free = int(re.search(r"Pages free:\s+(\d+)", s).group(1))
    return free * page / 2 ** 20


def other_lean():
    r = subprocess.run(["pgrep", "-x", "lean"], capture_output=True, text=True)
    return [x for x in r.stdout.split() if x.strip()]


def wait_swap(limit=3000.0, tries=20):
    # DEPARTURES.md D2: swap used above the line is accepted only when free memory exceeds 10 GB and no other Lean
    # process runs (the swap in use was stale at 3.54 GB for over 40 minutes with about 19 GB free).
    for i in range(tries):
        u, fr, ol = swap_used_mb(), free_mb(), other_lean()
        if not ol and (u <= limit or fr >= 10240):
            log(f"  swap used {u:.0f} M; free memory {fr:.0f} M; other Lean processes: none")
            return True
        log(f"  swap used {u:.0f} M, free {fr:.0f} M, other Lean {ol}: waiting 180 s ({i + 1}/{tries})")
        time.sleep(180)
    return False


def compile_file(relpath):
    if not wait_swap():
        log("  swap stayed high; compile skipped")
        return None, ""
    t0 = time.time()
    r = subprocess.run(["nice", "-n", "15", "lake", "env", "lean", relpath], cwd=PROJ, capture_output=True, text=True)
    out = r.stdout + r.stderr
    log(f"$ cd fable_independent_2026/lean_2026 && nice -n 15 lake env lean {relpath}   (exit {r.returncode}, "
        f"{time.time() - t0:.0f} s)")
    for line in out.rstrip().split("\n"):
        log("  | " + line)
    return r.returncode, out


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def decl_ranges(path, prefix):
    lines = open(path, encoding="utf-8").read().split("\n")
    starts = [(i + 1, m.group(1)) for i, l in enumerate(lines) for m in [re.match(r"theorem (\S+)", l)] if m]
    rng = []
    for j, (s, nm) in enumerate(starts):
        e = starts[j + 1][0] - 1 if j + 1 < len(starts) else len(lines)
        rng.append((nm, s, e))
    return [x for x in rng if x[0].startswith(prefix)]


def twin_check(path, out, prefix, fname):
    rng = decl_ranges(path, prefix)
    errs = [int(m.group(1)) for m in re.finditer(re.escape(fname) + r":(\d+):\d+: error", out)]
    res, stray = {}, []
    for ln in errs:
        hit = [nm for nm, s, e in rng if s <= ln <= e]
        if hit:
            res.setdefault(hit[0], []).append(ln)
        else:
            stray.append(ln)
    table = {nm: ("FAILS (bites)" if nm in res else "COMPILES (NOT BITING)") for nm, _, _ in rng}
    return table, stray


def axioms_ok(out):
    bad = []
    for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
        ax = {a.strip() for a in m.group(2).split(",") if a.strip()}
        if not ax <= STD:
            bad.append((m.group(1), sorted(ax)))
    n = len(re.findall(r"depends on axioms", out)) + len(re.findall(r"does not depend on any axioms", out))
    return bad, n


def main():
    log(f"GTL3 lean runs; pin {PIN}; project fable_independent_2026/lean_2026 (not edited)")
    log(f"lean-toolchain: {open(os.path.join(PROJ, 'lean-toolchain')).read().strip()}")
    summary, twins_all, ok = {}, {}, True
    for f in ("GTL3.lean", "GTL3_PROPOSED.lean"):
        p = os.path.join(HERE, f)
        log(f"\n== {f}  sha256 {sha(p)}")
        rc, out = compile_file(REL + f)
        bad, n = axioms_ok(out)
        nosorry = "sorry" not in out
        good = rc == 0 and nosorry and not bad and "error" not in out
        summary[f] = {"exit": rc, "axiom_lines": n, "nonstandard_axioms": bad, "no_sorry": nosorry, "ok": good}
        log(f"  -> exit {rc}; {n} #print axioms lines; non-standard axioms {bad or 'none'}; sorry: "
            f"{'none' if nosorry else 'FOUND'}; {'OK' if good else 'NOT OK'}")
        ok &= good
    for f, pre in (("GTL3_MUTATE.lean", "TWIN_"), ("GTL3_PROPOSED_MUTATE.lean", "TWIN_")):
        p = os.path.join(HERE, f)
        log(f"\n== {f}  sha256 {sha(p)}")
        rc, out = compile_file(REL + f)
        table, stray = twin_check(p, out, pre, f)
        for nm, w in table.items():
            log(f"  twin {nm}: {w}")
        allb = all(w.startswith("FAILS") for w in table.values()) and not stray and rc != 0
        log(f"  -> {sum(w.startswith('FAILS') for w in table.values())} of {len(table)} twins fail; stray errors "
            f"{stray or 'none'}; {'OK' if allb else 'NOT OK'}")
        twins_all[f] = {"twins": table, "stray_error_lines": stray, "exit": rc, "ok": allb}
        ok &= allb
    # cited: SV2_causality, compiled unchanged
    for f in ("SV2_causality.lean", "SV2_causality_MUTATE.lean"):
        p = os.path.join(PROJ, f)
        pin_bytes = subprocess.check_output(["git", "show", f"{PIN}:fable_independent_2026/lean_2026/{f}"], cwd=ROOT)
        same = open(p, "rb").read() == pin_bytes
        log(f"\n== cited {f}  sha256 {sha(p)}  bytes equal to the pin: {same}")
        rc, out = compile_file(f)
        if f == "SV2_causality.lean":
            bad, n = axioms_ok(out)
            good = same and rc == 0 and not bad and "sorry" not in out
            summary[f] = {"exit": rc, "bytes_equal_pin": same, "nonstandard_axioms": bad, "ok": good}
            log(f"  -> exit {rc}; axioms {bad or 'standard only'}; {'OK' if good else 'NOT OK'}")
        else:
            rng = decl_ranges(p, "")
            errs = [int(m.group(1)) for m in re.finditer(re.escape(f) + r":(\d+):\d+: error", out)]
            table = {nm: ("FAILS (bites)" if any(s <= e_ <= e for e_ in errs) else "COMPILES (NOT BITING)")
                     for nm, s, e in rng}
            for nm, w in table.items():
                log(f"  cited twin {nm}: {w}")
            good = same and rc != 0 and all(w.startswith("FAILS") for w in table.values())
            twins_all[f] = {"twins": table, "exit": rc, "bytes_equal_pin": same, "ok": good}
            log(f"  -> {'OK' if good else 'NOT OK'}")
        ok &= good
    log("\nALL LEAN RUNS OK" if ok else "\nA LEAN RUN IS NOT OK")
    with open(os.path.join(HERE, "lean_run.txt"), "w") as fh:
        fh.write("\n".join(LOG) + "\n")
    with open(os.path.join(HERE, "gtl3_twins.json"), "w") as fh:
        json.dump({"summary": summary, "twins": twins_all}, fh, indent=1)
    with open(os.path.join(HERE, "gtl3_twins.out"), "w") as fh:
        for f, d in twins_all.items():
            fh.write(f"{f}: {'OK' if d['ok'] else 'NOT OK'}\n")
            for nm, w in d["twins"].items():
                fh.write(f"  {nm}: {w}\n")
    sys.exit(0 if ok else 1)


main()
