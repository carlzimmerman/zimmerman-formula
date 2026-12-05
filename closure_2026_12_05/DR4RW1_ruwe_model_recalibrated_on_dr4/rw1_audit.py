#!/usr/bin/env python3
"""DR4RW1 velocity-free audit (FROZEN_CRITERIA.md section 0) and its planted twin.

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.
  python3 -I -B rw1_audit.py            clean run on the lane folder: must PASS
  python3 -I -B rw1_audit.py --twin     plants one forbidden token in a copy under work/: the check must FAIL
The forbidden tokens are assembled from pieces so that this file does not itself contain them.
"""
import sys
sys.dont_write_bytecode = True
import ast, os, re, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
J = "".join
TOKENS = [J(["vti", "lde"]), J(["v_p", "erp"]), J(["vp", "erp"]), J(["r", "_b"]), J(["rb_", "stat"]), J(["gam", "ma"]),
          J(["dm", "uE"]), J(["dm", "uN"]), J(["pm", "ra"]), J(["pm", "dec"]), J(["radial_", "velocity"]),
          J(["R_", "chance"]), J(["X", "c"]), J(["stage", "_F"]), J(["transf", "ormed2"]), J(["fa2", "_lib"]),
          J(["td1", "_lib"]), J(["tr1", "_core"]), J(["cs1", "_h4"]), J(["cs1", "_harness"]), J(["cs1", "_mocks"]),
          J(["wide_binary", "_pipeline"]), J(["ts2", "_lib"]), J(["fm1", "_lib"])]
WORD_ONLY = {J(["r", "_b"]), J(["X", "c"]), J(["cs1", "_h4"])}   # whole identifiers only (the H4 calibration json is read)
STDLIB = {"sys", "os", "json", "csv", "zlib", "math", "time", "signal", "hashlib", "resource", "argparse", "re", "ast", "glob",
          "io", "shutil", "subprocess", "tempfile", "itertools", "functools", "collections"}
THIRD = {"numpy", "scipy", "astropy"}


def check_dir(d):
    bad = []
    for fn in sorted(os.listdir(d)):
        if not fn.endswith(".py"):
            continue
        src = open(os.path.join(d, fn)).read()
        for t in TOKENS:
            if t in WORD_ONLY:          # short tokens: matched as whole identifiers (underscores count as letters)
                hit = re.search(r"(?<![A-Za-z0-9_])" + re.escape(t) + r"(?![A-Za-z0-9_])", src)
            else:                       # every other token: matched anywhere, as a substring
                hit = t in src
            if hit:
                bad.append(f"{fn}: token '{t}'")
        tree = ast.parse(src)
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module.split(".")[0]]
            for nm in names:
                if not (nm in STDLIB or nm in THIRD or nm.startswith("rw1_")):
                    bad.append(f"{fn}: import '{nm}' not allowed")
            if isinstance(node, ast.Call) and getattr(node.func, "attr", "") == "insert" and "sys.path" in ast.unparse(node.func):
                arg = ast.unparse(node.args[1]) if len(node.args) > 1 else ""
                if "__file__" not in arg:
                    bad.append(f"{fn}: sys.path insertion outside the lane folder ({arg})")
    return bad


def main():
    twin = "--twin" in sys.argv
    print("DR4RW1 velocity-free audit. Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both "
          "footings; kappa = 1/2 and 5.41 FITTED; adopts nothing.")
    if not twin:
        bad = check_dir(HERE)
        print(f"files checked: {sorted(f for f in os.listdir(HERE) if f.endswith('.py'))}")
        print("VELOCITY-FREE CHECK: " + ("PASS" if not bad else "FAIL\n  " + "\n  ".join(bad)))
        return 0 if not bad else 1
    d = os.path.join(HERE, "work", "audit_twin")
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    for fn in os.listdir(HERE):
        if fn.endswith(".py"):
            shutil.copy(os.path.join(HERE, fn), d)
    planted = os.path.join(d, "rw1_samples.py")
    with open(planted, "a") as f:
        f.write("\n" + TOKENS[0] + " = None\n")
    bad1 = check_dir(d)
    os.remove(planted)
    shutil.copy(os.path.join(HERE, "rw1_samples.py"), d)
    with open(planted, "a") as f:
        f.write("\nimport " + TOKENS[-1] + "\n")
    bad2 = check_dir(d)
    print(f"TWIN 1 (planted token): {'BITES (check FAILS)' if bad1 else 'DOES NOT BITE'}: {bad1}")
    print(f"TWIN 2 (planted import): {'BITES (check FAILS)' if bad2 else 'DOES NOT BITE'}: {bad2}")
    shutil.rmtree(d, ignore_errors=True)
    return 0 if (bad1 and bad2) else 1


if __name__ == "__main__":
    sys.exit(main())
