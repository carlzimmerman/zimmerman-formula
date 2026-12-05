#!/usr/bin/env python3
"""DR4TIA2 pair-velocity-free audit (FROZEN_CRITERIA.md section 0) over every tia2v_*.py file, and its planted twins.
  python3 -I -B tia2v_audit.py           must PASS
  python3 -I -B tia2v_audit.py --twin    plants a forbidden token, then a forbidden import, in copies under work/: both must FAIL
Forbidden tokens are assembled from pieces so that this file (which is itself checked) does not contain them.
POST HOC, information only. The registered label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import ast, os, re, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
J = "".join
TOKENS = [J(["vti", "lde"]), J(["v_p", "erp"]), J(["vp", "erp"]), J(["v_s", "ky"]), J(["vs", "ky"]), J(["r", "_b"]),
          J(["rb_", "stat"]), J(["gam", "ma"]), J(["dm", "uE"]), J(["dm", "uN"]), J(["delta", "_mu"]), J(["pm", "ra"]),
          J(["pm", "dec"]), J(["pm3", "a"]), J(["pm3", "d"]), J(["pm4", "a"]), J(["pm4", "d"]), J(["dv_", "kms"]),
          J(["radial_", "velocity"]), J(["X", "c"]), J(["R_", "chance"]), J(["wide_binary", "_pipeline"]), J(["build_", "catalog"]),
          J(["frozen", "_cuts"]), J(["vt_", "error"]), J(["wide_binaries", "_dr4"]), J(["tia1", "_lib"]), J(["tr1", "_core"]),
          J(["cs1", "_h4"]), J(["cs1", "_harness"]), J(["cs1", "_mocks"]), J(["td1", "_lib"]), J(["ts1", "_lib"]), J(["ts2", "_lib"]),
          J(["ts3", "_lib"]), J(["fm1", "_lib"]), J(["fa2", "_lib"]), J(["sx1", "_"]), J(["tia2", "g_"])]
WORD_ONLY = {J(["r", "_b"]), J(["X", "c"]), J(["cs1", "_h4"])}
STDLIB = {"sys", "os", "json", "csv", "zlib", "math", "time", "signal", "hashlib", "resource", "argparse", "re", "ast", "glob",
          "io", "shutil", "subprocess", "tempfile", "itertools", "functools", "collections"}
THIRD = {"numpy", "scipy", "astropy"}
RW1_DIR = J(["DR4RW1", "_ruwe_model_recalibrated_on_dr4"])


def check_dir(d):
    bad = []
    files = sorted(f for f in os.listdir(d) if f.startswith("tia2v_") and f.endswith(".py"))
    for fn in files:
        src = open(os.path.join(d, fn)).read()
        for t in TOKENS:
            hit = (re.search(r"(?<![A-Za-z0-9_])" + re.escape(t) + r"(?![A-Za-z0-9_])", src) if t in WORD_ONLY else t in src)
            if hit:
                bad.append(f"{fn}: token '{t}'")
        for node in ast.walk(ast.parse(src)):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module.split(".")[0]]
            for nm in names:
                if not (nm in STDLIB or nm in THIRD or nm.startswith("tia2v_") or nm == "rw1_model"):
                    bad.append(f"{fn}: import '{nm}' not allowed")
            if isinstance(node, ast.Call) and getattr(node.func, "attr", "") == "insert" and "sys.path" in ast.unparse(node.func):
                arg = ast.unparse(node.args[1]) if len(node.args) > 1 else ""
                if "__file__" not in arg and arg != "RW1":
                    bad.append(f"{fn}: sys.path insertion outside the lane folder ({arg})")
    src = open(os.path.join(d, "tia2v_lib.py")).read() if os.path.exists(os.path.join(d, "tia2v_lib.py")) else ""
    if src and RW1_DIR not in src:
        bad.append("tia2v_lib.py: RW1 path not the DR4RW1 folder")
    return bad, files


def audit():
    bad, _ = check_dir(HERE)
    return not bad, bad


def main():
    print("DR4TIA2 pair-velocity-free audit. POST HOC, information only; the registered label stays UNDECIDED on both footings; "
          "kappa = 1/2 and 5.41 FITTED; adopts nothing.")
    if "--twin" not in sys.argv:
        bad, files = check_dir(HERE)
        print(f"files checked: {files}")
        print("VELOCITY-FREE CHECK: " + ("PASS" if not bad else "FAIL\n  " + "\n  ".join(bad)))
        return 0 if not bad else 1
    d = os.path.join(HERE, "work", "audit_twin")
    res = []
    for k, plant in enumerate(("\n" + TOKENS[7] + "_hat = None\n", "\nimport " + TOKENS[21] + "\n")):
        shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        for fn in os.listdir(HERE):
            if fn.startswith("tia2v_") and fn.endswith(".py"):
                shutil.copy(os.path.join(HERE, fn), d)
        with open(os.path.join(d, "tia2v_lib.py"), "a") as f:
            f.write(plant)
        bad, _ = check_dir(d)
        res.append(bool(bad))
        print(f"TWIN {k + 1} ({'planted token' if k == 0 else 'planted import'}): {'BITES (check FAILS)' if bad else 'DOES NOT BITE'}: {bad}")
    shutil.rmtree(d, ignore_errors=True)
    return 0 if all(res) else 1


if __name__ == "__main__":
    sys.exit(main())
