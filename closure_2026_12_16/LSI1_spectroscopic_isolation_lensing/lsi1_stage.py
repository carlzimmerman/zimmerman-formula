#!/usr/bin/env python3
"""LSI1 staging (FROZEN_CRITERIA.md section 3; DEPARTURES D3): KSY1's staging loop (ksy1_stage.py, sha256-checked) executed
from its own source, as KLG1 ran it, with ONLY these replaced (each asserted to occur exactly once): the shear catalogue
(KiDS-Legacy, sha256-checked), the lens file, the random seed, and the output / checkpoint / log names.
  nice -n 17 python3 -I -B lsi1_stage.py --lenses <npz> --seed <int> --label K0|MAIN
    K0:   --lenses real_research/data/lensing_rar/lr_lenses.npz --seed 20261203  (KLG1's exact inputs)
    MAIN: --lenses closure_2026_12_16/LSI1_spectroscopic_isolation_lensing/lsi1_lenses.npz --seed 20261216
  -> real_research/data/lensing_rar/lsi1/lsi1_perlens_<label>.npz, lsi1_stage_<label>.out / .json
KSY1's own K1-K3 staging checks refer to the DR4.1 catalogue and lr_lenses; they print and are information only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import argparse, hashlib, os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KSY1_STAGE = os.path.join(REPO, "closure_2026_12_03", "KSY1_kids_outer_systematics", "ksy1_stage.py")
KSY1_STAGE_SHA = "a378aadb7c00e9087615b211e3692e09d8e390563973457a506ef05f06eabd6f"
CAT = os.path.join(REPO, "real_research", "data", "lensing_rar", "klg1_kids_legacy", "KiDS_Legacy_NS_unblind_final.fits")
CAT_SHA = "954aaad3544017b6e073ed95a76c267bdd6e4394dc2e2b4edce76a10bd54ab40"
OUTD = os.path.join(REPO, "real_research", "data", "lensing_rar", "lsi1")
ap = argparse.ArgumentParser(); ap.add_argument("--lenses", required=True); ap.add_argument("--seed", type=int, required=True)
ap.add_argument("--label", required=True, choices=("K0", "MAIN")); ap.add_argument("--skip-cat-sha", action="store_true")
a = ap.parse_args(); lens = os.path.abspath(a.lenses)
if not a.skip_cat_sha:
    h = hashlib.sha256()
    with open(CAT, "rb") as f:
        for blk in iter(lambda: f.read(1 << 24), b""): h.update(blk)
    if h.hexdigest() != CAT_SHA: sys.exit(f"lsi1_stage: Legacy catalogue sha256 {h.hexdigest()} != {CAT_SHA}")
    print("Legacy catalogue sha256 OK", flush=True)
raw = open(KSY1_STAGE, "rb").read()
if hashlib.sha256(raw).hexdigest() != KSY1_STAGE_SHA: sys.exit("lsi1_stage: ksy1_stage.py sha256 differs")
src = raw.decode()
REPL = [
    ('OUTF = os.path.join(D, "ksy1_perlens_R.npz"); CKPT = os.path.join(D, "ksy1_stage_ckpt.npz")', 'OUTF = LSI_OUT; CKPT = LSI_CKPT'),
    ("F = os.path.join(D, 'KiDS_DR4.1_SOM_gold_WL_cat.fits')", "F = LSI_CAT"),
    ("ln = np.load(os.path.join(D, 'lr_lenses.npz'))", "ln = np.load(LSI_LENS)"),
    ("rng = np.random.default_rng(20261203)", "rng = np.random.default_rng(LSI_SEED)"),
    ("patch, Q = patch_edges(np.asarray(ln['ra'], 'f8'), np.asarray(ln['dec'], 'f8')); rpatch = apply_edges(raS[ridx], decS[ridx], Q)",
     "patch, rpatch = LSI_PATCHES(np.asarray(ln['ra'], 'f8'), np.asarray(ln['dec'], 'f8'), raS[ridx], decS[ridx], patch_edges, apply_edges)"),
    ('json.dump(res, open(os.path.join(HERE, "ksy1_stage.json"), "w"), indent=1)', 'json.dump(res, open(LSI_JSON, "w"), indent=1)'),
    ('open(os.path.join(HERE, "ksy1_stage.out"), "w").write("\\n".join(LOG) + "\\n")', 'open(LSI_LOG, "w").write("\\n".join(LOG) + "\\n")'),
]
for old, new in REPL:
    n = src.count(old)
    if n != 1: sys.exit(f"lsi1_stage: expected one occurrence of {old!r}, found {n}")
    src = src.replace(old, new)
def LSI_PATCHES(lra, ldec, rra, rdec, patch_edges, apply_edges, npatch=50):
    """D4: KSY1's patches when lenses lie both north and south of dec -15 (K0: unchanged); otherwise the same RA-quantile
    rule over the one region, randoms assigned by the same edges (clipped)."""
    if (ldec < -15).any() and (ldec >= -15).any():
        p, Q = patch_edges(lra, ldec); return p, apply_edges(rra, rdec, Q)
    import numpy as np
    q = np.quantile(lra, np.linspace(0, 1, npatch + 1)); q[0] -= 1e-6; q[-1] += 1e-6
    f = lambda r: np.clip(np.searchsorted(q, r, side="right") - 1, 0, npatch - 1); return f(lra), f(rra)
os.makedirs(OUTD, exist_ok=True); out = os.path.join(OUTD, f"lsi1_perlens_{a.label}.npz")
NS = {"__file__": KSY1_STAGE, "__name__": "__main__", "LSI_CAT": CAT, "LSI_LENS": lens, "LSI_SEED": a.seed,
      "LSI_OUT": out, "LSI_PATCHES": LSI_PATCHES, "LSI_CKPT": out.replace(".npz", "_ckpt.npz"),
      "LSI_JSON": os.path.join(HERE, f"lsi1_stage_{a.label}.json"), "LSI_LOG": os.path.join(HERE, f"lsi1_stage_{a.label}.out")}
print(f"LSI1 stage [{a.label}]: lenses {os.path.basename(lens)}, seed {a.seed} -> {os.path.basename(out)}", flush=True)
exec(compile(src, KSY1_STAGE, "exec"), NS)
