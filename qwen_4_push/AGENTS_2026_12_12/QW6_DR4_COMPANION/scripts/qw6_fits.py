#!/usr/bin/env python3
"""QW6_DR4_COMPANION: run the record's own frozen estimator on the tier/screen subsets.

The estimator is prep_2026/gaia_dr4_prep/wide_binary_pipeline.py, sha256-pinned, invoked exactly as
dr4_release_day.sh step O9 invoked it (its own --catalog path, default seed 20261216). Nothing is
re-implemented: the script only launches it and parses the two 'catalog [a0 ...]' fit lines.

Run:  python3 -B .../scripts/qw6_fits.py [--only NAME] [--force]
Out:  captures/<name>.out  (the pipeline's whole stdout, committed)
      QW6_DR4_COMPANION_fits.json  (parsed gamma-hat / sigma_fit / chi2 / bins / kappa per subset)

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, os, re, subprocess, time

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
PIPE = os.path.join(REPO, "prep_2026", "gaia_dr4_prep", "wide_binary_pipeline.py")
PIPE_SHA = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
CAP = os.path.join(LANE, "captures")
SUB = os.path.join(LANE, "_scratch", "subsets")
OUTJSON = os.path.join(LANE, "QW6_DR4_COMPANION_fits.json")

SUBSETS = [
    ("base", os.path.join(REL, "wide_binaries_dr4.csv"), 7416,
     "the registered primary catalogue (T0)"),
    ("ruwe115", os.path.join(SUB, "ruwe115.csv"), 7193,
     "RUWE < 1.15 both components (T0R; byte-identical to TWV1 R1)"),
    ("rchance001", os.path.join(SUB, "rchance001.csv"), 6599,
     "ladder rung R_chance < 0.001"),
    ("sep3_20", os.path.join(SUB, "sep3_20.csv"), 4994,
     "ladder rung 3 <= s < 20 kAU"),
    ("nss_off", os.path.join(REL, "nss_off_rung_dr4.csv"), 7909,
     "ladder rung NSS-off probe, s < 30 kAU"),
    ("ruwe115_rchance001", os.path.join(SUB, "ruwe115_rchance001.csv"), 6410,
     "R_chance < 0.001 with RUWE < 1.15 both (differential test)"),
    ("ruwe115_sep3_20", os.path.join(SUB, "ruwe115_sep3_20.csv"), 4844,
     "3-20 kAU with RUWE < 1.15 both (differential test)"),
    ("nss_off_ruwe115", os.path.join(SUB, "nss_off_ruwe115.csv"), 7597,
     "NSS-off probe with RUWE < 1.15 both (differential test)"),
]

RX = {
    "canonical": re.compile(r"catalog \[a0 canonical\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)\s+"
                            r"\(chi2/bin=([0-9.]+), bins=([0-9]+), kappa=([0-9.]+)\)"),
    "alt": re.compile(r"catalog \[a0 alt footing\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)\s+"
                      r"\(chi2/bin=([0-9.]+), bins=([0-9]+), kappa=([0-9.]+)\)"),
}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    got = sha(PIPE)
    if got != PIPE_SHA:
        raise SystemExit(f"FATAL: pipeline sha256 {got} != frozen {PIPE_SHA}")
    os.makedirs(CAP, exist_ok=True)
    res: dict = json.load(open(OUTJSON)) if os.path.exists(OUTJSON) else {}
    res.setdefault("_meta", dict(pipeline=os.path.relpath(PIPE, REPO), pipeline_sha256=got,
                                 seed=20261216, note="frozen pipeline --catalog path, parsed fit lines only",
                                 termination=("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
                                              "footings never pooled; adopts nothing; changes no gate word.")))
    for name, path, n_exp, note in SUBSETS:
        if a.only and name != a.only:
            continue
        capp = os.path.join(CAP, f"{name}.out")
        if os.path.exists(capp) and not a.force and name in res:
            print(f"[skip] {name} (capture exists)")
            continue
        if not os.path.exists(path):
            raise SystemExit(f"missing subset {path}; run qw6_subsets.py first")
        rel = os.path.relpath(path, REPO)
        t0 = time.time()
        p = subprocess.run(["nice", "-n", "10", "python3", "-B", PIPE, "--catalog", rel],
                           cwd=REPO, capture_output=True, text=True)
        dt = time.time() - t0
        if p.returncode != 0:
            raise SystemExit(f"pipeline failed on {name}: rc={p.returncode}: {p.stderr[-2000:]}")
        open(capp, "w").write(p.stdout)
        fits: dict = {}
        mn = re.search(r"\[catalog\] .*: N=(\d+)", p.stdout)
        n_used = int(mn.group(1)) if mn else None
        for foot, rx in RX.items():
            m = None
            for ln in p.stdout.splitlines():
                m2 = rx.search(ln)
                if m2:
                    m = m2
            if m is None:
                raise SystemExit(f"no parsed fit line for {name}/{foot}")
            fits[foot] = dict(N=n_used, gamma=float(m.group(1)), sigma_fit=float(m.group(2)),
                              chi2_per_bin=float(m.group(3)), bins=int(m.group(4)),
                              kappa=float(m.group(5)))
        rec = dict(subset=rel, note=note, n_expected=n_exp, seconds=round(dt, 1), fits=fits)
        res[name] = rec
        print(f"[fit] {name:20s} N={n_used} "
              f"can {fits['canonical']['gamma']:.4f}+-{fits['canonical']['sigma_fit']:.4f}  "
              f"alt {fits['alt']['gamma']:.4f}+-{fits['alt']['sigma_fit']:.4f}  ({dt:.0f}s)")
        json.dump(res, open(OUTJSON, "w"), indent=1)
    json.dump(res, open(OUTJSON, "w"), indent=1)
    print(f"wrote {os.path.relpath(OUTJSON, REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
