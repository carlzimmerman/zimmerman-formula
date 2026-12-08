#!/usr/bin/env python3
"""KLG1 staging (KLG1_CRITERIA.md, frozen): KSY1's staging loop (ksy1_stage.py, sha256-checked) executed from its own
source with ONLY the input catalogue path, the output / checkpoint paths and its log / json file names replaced (each
replacement asserted to occur exactly once). Estimator, columns, cuts, bins, weights, randoms (seed 20261203), patches,
checkpointing and SIGTERM handling are KSY1's code, unchanged.
  nice -n 17 python3 -I -B klg1_stage.py --cat <plain .fits> --out <npz> [--label K1000|LEGACY]
KSY1's own K1-K3 staging checks run as in KSY1 and print; K1 (CFG110 sums) and K3 (cfg96 patches) refer to the DR4.1
catalogue, so on LEGACY K1 is expected to print FAIL and is information only (not a KLG1 control).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import argparse, hashlib, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KSY1_STAGE = os.path.join(REPO, "closure_2026_12_03", "KSY1_kids_outer_systematics", "ksy1_stage.py")
KSY1_STAGE_SHA = "a378aadb7c00e9087615b211e3692e09d8e390563973457a506ef05f06eabd6f"

ap = argparse.ArgumentParser()
ap.add_argument("--cat", required=True, help="plain (not gzipped) FITS shear catalogue")
ap.add_argument("--out", required=True, help="per-lens sums npz (put it under real_research/data/lensing_rar/klg1_kids_legacy/)")
ap.add_argument("--label", default="LEGACY", choices=("K1000", "LEGACY"))
a = ap.parse_args()
cat = os.path.abspath(a.cat); out = os.path.abspath(a.out)
if cat.endswith(".gz"): sys.exit("klg1_stage: --cat must be a plain .fits (gunzip first)")
if not os.path.exists(cat): sys.exit(f"klg1_stage: catalogue not found: {os.path.basename(cat)}")

raw = open(KSY1_STAGE, "rb").read(); sha = hashlib.sha256(raw).hexdigest()
if sha != KSY1_STAGE_SHA: sys.exit(f"klg1_stage: ksy1_stage.py sha256 {sha} != frozen {KSY1_STAGE_SHA}")
src = raw.decode()

REPL = [  # (KSY1 text, KLG1 text): the only differences from KSY1's loop
    ('OUTF = os.path.join(D, "ksy1_perlens_R.npz"); CKPT = os.path.join(D, "ksy1_stage_ckpt.npz")',
     'OUTF = KLG1_OUT; CKPT = KLG1_CKPT'),
    ("F = os.path.join(D, 'KiDS_DR4.1_SOM_gold_WL_cat.fits')",
     "F = KLG1_CAT"),
    ('json.dump(res, open(os.path.join(HERE, "ksy1_stage.json"), "w"), indent=1)',
     'json.dump(res, open(KLG1_JSON, "w"), indent=1)'),
    ('open(os.path.join(HERE, "ksy1_stage.out"), "w").write("\\n".join(LOG) + "\\n")',
     'open(KLG1_LOG, "w").write("\\n".join(LOG) + "\\n")'),
]
for old, new in REPL:
    n = src.count(old)
    if n != 1: sys.exit(f"klg1_stage: expected exactly one occurrence of {old!r}, found {n}")
    src = src.replace(old, new)

base = os.path.splitext(out)[0]
NS = {"__file__": KSY1_STAGE, "__name__": "__main__",          # KSY1's HERE / REPO / D resolve exactly as in KSY1
      "KLG1_CAT": cat, "KLG1_OUT": out, "KLG1_CKPT": base + "_ckpt.npz",
      "KLG1_JSON": os.path.join(HERE, f"klg1_stage_{a.label}.json"), "KLG1_LOG": os.path.join(HERE, f"klg1_stage_{a.label}.out")}
print(f"KLG1 stage [{a.label}]: ksy1_stage.py sha256 OK; catalogue {os.path.basename(cat)} -> {os.path.basename(out)}", flush=True)
exec(compile(src, KSY1_STAGE, "exec"), NS)
