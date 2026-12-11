#!/usr/bin/env python3
"""GRAVCERT K0/K1 controls.

K0: the record's Lean anchors are exact -- every anchor file is byte-frozen by SHA-256 and every
    required declaration/statement is present.  K1: a planted false premise (Mbh_pos's sign flipped
    in a temporary copy of the master module) is caught by the build while the clean master passes.

Usage:
  python3 gravecert_k0.py --lean <lean-binary> --leanpath <path> --root <GRAVCERT dir> [--k1]
Writes gravecert_k0.json and prints PASS/FAIL per check; exit 1 if any check fails.
No network.  No number is invented.
"""
import argparse, hashlib, json, os, re, shutil, subprocess, sys, tempfile

FROZEN = {
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_FULL.lean":
        "5bc55355dfc69314624bc34ae277aa9bf1e2f573b0e551a448e13ec1cc9a7ecb",
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_A12.lean":
        "edcf35e474fd2ce1d5e5cf2a44315d14a2016b15e9ff48aac9f3b0c33e305dc9",
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_A13.lean":
        "e786ba50bd073e62f6e3e5524680c7689add9cb82ce698c295d1b66cf0c75369",
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_A14.lean":
        "5d4c831c07d5bb95c412c99f303b81d9d9b18386eacf8f57f4878c7e110ea5d6",
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_A10.lean":
        "6fe210990ae9b2c3ef40c3ea823aa38fd18bc55c304ad4d8ea36bec58d2e20d5",
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_A5.lean":
        "8b46920ac55ec69af7a72f0bd485bb3086bdf648f974a24dbf64350fd40b6242",
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_FS.lean":
        "36165226d7c0f6cef84e4086222434ae94d2b1e461c36847e405f6cb693d9b5a",
    "closure_2026_12_10/FPC1_first_principles_chain/FPC1_BH.lean":
        "ec74d8873d9e0564877807779be03ebf7bc35a49c615638417d5916f15b4c9bd",
    "fable_independent_2026/lean_2026/BHS1/Covariant.lean":
        "0eaa126dbec108768e9a38a63ca839cc351599770153075834427e68000c9af0",
    "fable_independent_2026/lean_2026/BHS1/Variations.lean":
        "02ce4896d8b10808399fddf1e42db462e6304603f10a82625b6e30ba93ce5e87",
    "fable_independent_2026/lean_2026/BHS1/Stationary.lean":
        "d0760ebdf8c3969ecfa55e85045324e7b722c98d40bad0e35aed4591e60b489f",
    "fable_independent_2026/lean_2026/BHS1/Stealth.lean":
        "f84af10b723e8965c827c49673c7e0531f4e2cf2995260e46320938a8a1f6386",
    "fable_independent_2026/lean_2026/BHS1/Horizons.lean":
        "f34f4e83294c9effa86f9ab6f12825b267c0eafd0bca5ef05e5ba83b073169b5",
    "fable_independent_2026/lean_2026/BHS1/FarZone.lean":
        "cb0bf18b636104aefd30fd8cf188d1f8e1581815f145ba17f58b7b1e2345d2b2",
}

# (file relative to repo root, required exact substring)
STRINGS = [
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_FULL.lean",
     "theorem full_chain (F : FullPremises) :"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_FULL.lean",
     "BackgroundHolds F ∧ ClockFRWHolds F ∧ StaticAll F ∧"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_A12.lean", "theorem jeans_derived"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_A13.lean", "theorem T8_background_on"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_A14.lean", "theorem charge_const_I"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_A10.lean", "def ELtau"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_A5.lean",
     "theorem L5_cold_iff_muK_zero"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_FS.lean", "theorem static_chain"),
    ("closure_2026_12_10/FPC1_first_principles_chain/FPC1_BH.lean", "def BHHolds"),
    ("fable_independent_2026/lean_2026/BHS1/Covariant.lean", "theorem stealth_covariant"),
    ("fable_independent_2026/lean_2026/BHS1/Covariant.lean", "theorem sds_einstein"),
    ("fable_independent_2026/lean_2026/BHS1/Covariant.lean", "theorem inverse"),
    ("fable_independent_2026/lean_2026/BHS1/Covariant.lean", "Q = 1 at every chart point"),
    ("fable_independent_2026/lean_2026/BHS1/Variations.lean",
     "theorem stealth_solves_A_hilbert"),
    ("fable_independent_2026/lean_2026/BHS1/Variations.lean", "gr-qc/9712019v1"),
    ("fable_independent_2026/lean_2026/BHS1/Variations.lean", "eqs. (4.66)-(4.67)"),
    ("fable_independent_2026/lean_2026/BHS1/Variations.lean",
     "def SolvesA (s M Lam mu gam K : ℝ)"),
    ("fable_independent_2026/lean_2026/BHS1/Stationary.lean",
     "theorem stealth_action_stationary"),
    ("fable_independent_2026/lean_2026/BHS1/Stationary.lean", "HilbertIntegrated"),
    ("fable_independent_2026/lean_2026/BHS1/Horizons.lean", "theorem killing_horizon"),
    ("fable_independent_2026/lean_2026/BHS1/Horizons.lean", "theorem sound_horizon"),
    ("fable_independent_2026/lean_2026/BHS1/Horizons.lean", "theorem sound_horizon_unique"),
    ("fable_independent_2026/lean_2026/BHS1/Horizons.lean", "theorem photon_sphere"),
    ("fable_independent_2026/lean_2026/BHS1/Horizons.lean", "theorem shadow_b"),
    ("fable_independent_2026/lean_2026/BHS1/FarZone.lean", "theorem rM_unit"),
    ("fable_independent_2026/lean_2026/BHS1/Stealth.lean", "theorem lawJ_deriv"),
    ("fable_independent_2026/lean_2026/BHS1/Stealth.lean", "theorem one_sub_f_nonneg"),
    ("fable_independent_2026/lean_2026/BHS1/Stealth.lean", "theorem pg_norm"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT.lean",
     "structure GravPremises extends FPC1Full.FullPremises"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT.lean",
     "theorem gravity_certified (P : GravPremises) :"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT.lean",
     "Horizon.stealth_solves_A_hilbert_all"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT.lean",
     "Horizon.held_J_stress_unbounded"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT_Horizon.lean",
     "theorem stealth_solves_A_hilbert_all"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT_Horizon.lean",
     "theorem held_clock_no_regular_extension"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT_Horizon.lean",
     "theorem pg_chart_through_horizon"),
    ("deepseek_push/AGENTS_2026_12_10/GRAVCERT/GRAVCERT_Jstress.lean",
     "theorem held_J_stress_unbounded"),
]

MD_STRINGS = ["GRAVITY CERTIFIED", "Carroll", "4.66", "r = 2M", "held clock"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lean", required=True)
    ap.add_argument("--leanpath", required=True)
    ap.add_argument("--root", required=True)
    ap.add_argument("--repo", required=True)
    ap.add_argument("--k1", action="store_true")
    args = ap.parse_args()

    checks, ok = [], True

    def add(name, passed, detail):
        nonlocal ok
        checks.append({"check": name, "pass": bool(passed), "detail": detail})
        ok = ok and bool(passed)

    # K0: byte hashes of the record anchors
    for rel, want in FROZEN.items():
        p = os.path.join(args.repo, rel)
        got = sha256(p) if os.path.exists(p) else None
        add("K0-hash " + rel, got == want, "sha256 " + str(got))

    # K0: exact declaration / statement strings
    for rel, s in STRINGS:
        p = os.path.join(args.repo, rel)
        present = False
        if os.path.exists(p):
            with open(p, encoding="utf-8", errors="replace") as f:
                present = s in f.read()
        add("K0-string " + rel + " :: " + s, present, "found" if present else "MISSING")

    # K0: the result document must exist and carry the word, the locator, the horizon statement
    md = os.path.join(args.root, "GRAVCERT.md")
    text = open(md, encoding="utf-8", errors="replace").read() if os.path.exists(md) else ""
    for s in MD_STRINGS:
        add("K0-md " + s, s in text, "found" if s in text else "MISSING")

    # K0: no sorry / axiom / native_decide in the GRAVCERT sources
    for name in ["GRAVCERT_Horizon.lean", "GRAVCERT_Jstress.lean", "GRAVCERT.lean",
                 "GRAVCERT_Axioms.lean"]:
        p = os.path.join(args.root, name)
        bad = ""
        if os.path.exists(p):
            t = open(p, encoding="utf-8", errors="replace").read()
            for pat in [r"\bsorry\b", r"(?m)^axiom\b", r"\bnative_decide\b"]:
                if re.search(pat, t):
                    bad += pat + " "
        add("K0-clean " + name, bad == "", "no sorry/axiom/native_decide" if bad == "" else bad)

    # K1: planted false premise in a temp copy of the master module must be caught
    if args.k1:
        src = os.path.join(args.root, "GRAVCERT.lean")
        with open(src, encoding="utf-8") as f:
            master = f.read()
        planted = master.replace("Mbh_pos : 0 < Mbh", "Mbh_pos : Mbh < 0", 1)
        add("K1-plant-present", planted != master, "Mbh_pos sign flipped")
        tmpd = tempfile.mkdtemp(prefix="gravk1_")
        try:
            tp = os.path.join(tmpd, "GRAVCERT_K1.lean")
            with open(tp, "w", encoding="utf-8") as f:
                f.write(planted)
            env = dict(os.environ)
            env["LEAN_PATH"] = args.leanpath
            r = subprocess.run([args.lean, "-R", args.root, tp], capture_output=True, text=True,
                               env=env, timeout=600)
            err = r.stdout + r.stderr
            caught = r.returncode != 0 and "error" in err
            add("K1-planted-caught", caught,
                "exit %d; %s" % (r.returncode, (err.strip().splitlines() or [""])[0][:160]))
            clean = subprocess.run([args.lean, "-R", args.root, src], capture_output=True,
                                   text=True, env=env, timeout=600)
            add("K1-clean-passes", clean.returncode == 0,
                "exit %d" % clean.returncode)
        finally:
            shutil.rmtree(tmpd, ignore_errors=True)

    out = {"ok": ok, "checks": checks, "n": len(checks),
           "n_pass": sum(1 for c in checks if c["pass"])}
    with open(os.path.join(args.root, "gravecert_k0.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("K0/K1: %d/%d PASS" % (out["n_pass"], out["n"]))
    for c in checks:
        if not c["pass"]:
            print("FAIL", c["check"], "::", c["detail"])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
