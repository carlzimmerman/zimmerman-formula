#!/usr/bin/env python3
"""DR4RES1: code-path test of the wide-binary part of the generator and of its Lean certificate, before any DR4
wide-binary result exists. NON-SCORING: nothing it reads is a result and nothing of it is kept but PASS / FAIL counts.

  python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_wb_codepath_test.py

Inputs, in a temporary folder only:
  (1) the DR3 dry-run outcome map pair (dry_run_dr3/outcome_map_dr3_dryrun.out / .json), renamed to the DR4 names;
  (2) seven SYNTHETIC cases written by the frozen scorer itself (dr4_outcome_map.py, unmodified, run with --gamma,
      --sigma-fit, --sig, --R, --sigma-R, --N-R and the tag "SYNTHETIC FORMAT TEST, NOT DATA"), one per label branch:
      LAW_FIRST_EXCLUDED, SCREENED_EXCLUDED, BOTH_EXCLUDED, GUARD_ZONE, SUB_NEWTON_NO_VERDICT, UNDECIDED_GATE,
      UNDECIDED_ROBUSTNESS, and the R words KILLED, CONSISTENT, UNDECIDED.
For each: the generator (--codepath-test) must write the note with its wide-binary part, tectonic must compile it
offline, and every wide-binary Lean theorem must compile while its negation (the twin) fails. The Lean theorems of all
cases are compiled together in one file (namespaces per case) to keep the cost to two compiles.
Output: DR4RES1_wb_codepath_test.out (counts and words only, no number). Sockets disabled; network-deny sandbox.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import json, os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
OM = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py")
DRY = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/dry_run_dr3")
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["nice", "-n", "15", "sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
TAG = "SYNTHETIC FORMAT TEST, NOT DATA"
# (name, gamma, sigma_fit, sigma_sys defs, R, sigma_R, N_R, expected canonical label, expected R word)
SYN = [("lawfirst", 0.95, 0.01, "b=0.02,a=0.02,e=0.02,g2=0.02", 1.5, 0.1, 100, "LAW_FIRST_EXCLUDED", "KILLED"),
       ("screened", 1.15, 0.01, "b=0.01,a=0.01,e=0.01,g2=0.01", 1.0, 0.001, 100, "SCREENED_EXCLUDED", "CONSISTENT"),
       ("both", 1.095, 0.005, "b=0.005,a=0.005,e=0.005,g2=0.005", 1.05, 0.1, 100, "BOTH_EXCLUDED", "UNDECIDED"),
       ("guard", 1.25, 0.01, "b=0.02,a=0.02,e=0.02,g2=0.02", 1.05, 0.1, 100, "GUARD_ZONE", "UNDECIDED"),
       ("subnewton", 0.80, 0.02, "b=0.02,a=0.02,e=0.02,g2=0.02", 1.05, 0.1, 100, "SUB_NEWTON_NO_VERDICT", "UNDECIDED"),
       ("gate", 1.05, 0.02, "b=0.06,a=0.02,e=0.02,g2=0.02", 1.05, 0.1, 100, "UNDECIDED_GATE", "UNDECIDED"),
       ("robust", 1.0, 0.01, "b=0.01,a=0.02,e=0.06,g2=0.02", 1.05, 0.1, 100, "UNDECIDED_ROBUSTNESS", "UNDECIDED")]


def run(cmd, cwd=ROOT):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def main():
    out = ["DR4RES1 wide-binary code-path test (NON-SCORING: DR3 dry-run pair and synthetic scorer outputs; nothing kept but these lines)"]
    ok_all = True
    T = tempfile.mkdtemp(prefix="dr4res1_wb_")
    try:
        cases = [("dr3dryrun", None)] + [(s[0], s) for s in SYN]
        lean_all, lean_mut, names_all = [], [], []
        missing = os.path.join(T, "missing.json")
        json.dump([], open(missing, "w"))
        for name, syn in cases:
            rel = os.path.join(T, name, "release")
            os.makedirs(rel)
            shutil.copytree(os.path.join(ROOT, REL, "milky_way"), os.path.join(rel, "milky_way"))
            shutil.copy(os.path.join(ROOT, REL, "G3_chunk_sha256.txt"), rel)
            if syn is None:
                shutil.copy(os.path.join(DRY, "outcome_map_dr3_dryrun.json"), os.path.join(rel, "outcome_map_dr4.json"))
                shutil.copy(os.path.join(DRY, "outcome_map_dr3_dryrun.out"), os.path.join(rel, "outcome_map_dr4.out"))
                want = None
            else:
                _, g, sf, sysd, R, sR, NR, want, rwant = syn
                r = run([sys.executable, "-I", "-B", OM, "--gamma", f"canonical={g},alt={g}", "--sigma-fit", f"canonical={sf},alt={sf}",
                         "--sig", f"canonical:{sysd}", "--sig", f"alt:{sysd}", "--R", str(R), "--sigma-R", str(sR), "--N-R", str(NR),
                         "--tag", TAG, "--out", os.path.join(rel, "outcome_map_dr4.out"), "--json-out", os.path.join(rel, "outcome_map_dr4.json")])
                if r.returncode != 0:
                    out.append(f"FAIL {name}: the frozen scorer refused the synthetic input"); ok_all = False; continue
                J = json.load(open(os.path.join(rel, "outcome_map_dr4.json")))
                got = (J["footings"]["canonical"]["label"], J["R"]["label"])
                if got != (want, rwant):
                    out.append(f"FAIL {name}: the scorer printed {got}, the case was built for {(want, rwant)}"); ok_all = False; continue
            od = os.path.join(T, name, "out")
            os.makedirs(od)
            r = run([sys.executable, "-I", "-B", os.path.join(HERE, "DR4RES1_generate.py"), "--ledger-json", os.path.join(HERE, "ledger", "LEDGER_DR4RES1.json"),
                     "--missing-json", missing, "--build-utc", "CODEPATH-TEST", "--release-dir", rel, "--r-json", os.path.join(T, "absent.json"),
                     "--out-dir", od, "--codepath-test"])
            if r.returncode != 0 or "wide-binary part included" not in r.stdout:
                out.append(f"FAIL {name}: generator: {(r.stdout + r.stderr).replace(T, '<tmp>').strip()[-200:]}"); ok_all = False; continue
            tx = run(SANDBOX + ["tectonic", "--only-cached", "DR4RES1_gaia_dr4_results_2026.tex"], cwd=od)
            tex = open(os.path.join(od, "DR4RES1_gaia_dr4_results_2026.tex")).read()
            has_wb = "WAITING" not in tex.split("\\section{Wide binaries", 1)[1].split("\\section", 1)[0] and "\\codepathbanner" in tex
            lean = open(os.path.join(od, "DR4RES1.lean")).read()
            leanm = open(os.path.join(od, "DR4RES1_MUTATE.lean")).read()
            blocks = re.findall(r"(?ms)^theorem (wb_\S+) :\n    (.*?) := (by .*?)$", lean)
            blocks_m = re.findall(r"(?ms)^theorem (wb_\S+) :\n    (.*?) := (by .*?)$", leanm)
            lean_all.append(f"namespace C_{name}\n" + "\n".join(f"theorem {n} :\n    {s} := {p}\n" for n, s, p in blocks) + f"end C_{name}\n")
            lean_mut.append(f"namespace M_{name}\n" + "\n".join(f"theorem {n} :\n    {s} := {p}\n" for n, s, p in blocks_m) + f"end M_{name}\n")
            names_all += [f"{name}.{n}" for n, _, _ in blocks]
            good = tx.returncode == 0 and has_wb and len(blocks) >= 3 and len(blocks) == len(blocks_m)
            ok_all &= good
            out.append(f"{'PASS' if good else 'FAIL'} {name}: generator wrote the wide-binary part; tectonic exit {tx.returncode}; "
                       f"{len(blocks)} wide-binary Lean theorems" + (f"; scorer label {want}" if want else "; DR3 dry-run pair"))
        head = "import Mathlib\n\n"
        pa, pm = os.path.join(T, "WB_all.lean"), os.path.join(T, "WB_all_MUTATE.lean")
        open(pa, "w").write(head + "\n".join(lean_all))
        open(pm, "w").write(head + "\n".join(lean_mut))
        ra = run(SANDBOX + ["lake", "env", "lean", pa], cwd=LEAN_DIR)
        rm = run(SANDBOX + ["lake", "env", "lean", pm], cwd=LEAN_DIR)
        good = ra.returncode == 0 and "error" not in ra.stdout + ra.stderr
        ok_all &= good
        out.append(f"{'PASS' if good else 'FAIL'} Lean, all cases together: {len(names_all)} wide-binary theorems, exit {ra.returncode} (must be 0)")
        if not good:
            out += ["     " + l for l in (ra.stdout + ra.stderr).replace(T, "<tmp>").splitlines()[:30]]
        lines = open(pm).read().splitlines()
        starts = [i + 1 for i, l in enumerate(lines) if l.startswith("theorem ")]
        errs = [int(x) for x in re.findall(r"WB_all_MUTATE\.lean:(\d+):\d+: error", rm.stdout + rm.stderr)]
        bitten = sum(1 for i, s in enumerate(starts) if any(s <= e < (starts[i + 1] if i + 1 < len(starts) else len(lines) + 1) for e in errs))
        good = rm.returncode != 0 and bitten == len(starts)
        ok_all &= good
        out.append(f"{'PASS' if good else 'FAIL'} Lean twin, all cases together: {bitten} of {len(starts)} negated theorems fail, exit {rm.returncode} (must not be 0)")
    finally:
        shutil.rmtree(T, ignore_errors=True)
    out.append(f"WB CODE PATH: {'PASS' if ok_all else 'FAIL'}")
    open(os.path.join(HERE, "DR4RES1_wb_codepath_test.out"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
