#!/usr/bin/env python3
"""DR4PAR1 twin T1 and the stdout check of E1 (criteria FROZEN_CRITERIA.md). NEW CODE; seed_sweep.py imported read-only, unchanged.

T1: build k's catalogue (the parallel sweep's own CSV) is refitted by seed_sweep's own fit_via_pipeline_cli with the fit seed
20261216 + 1000 instead of 20261216; that fit replaces build k's fit in a copy of the parallel manifest (written to --out-manifest,
outside the repo), and the comparison against the committed reference must then FAIL.
S1: the committed reference's build-0 CSV (seed_k0/final_g50.csv, read only) is refitted at the registered seed with the same argv:
its stdout sha256 must equal the reference's recorded build-0 stdout_sha256 (the pipeline prints the catalogue path, so a sweep under
another tag differs in that leaf only because the path differs).
  python3 -B par1_twin_t1.py --manifest NEW.json --ref REF.json --k 7 --out-manifest TWIN.json
"""
import sys
sys.dont_write_bytecode = True
import argparse, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "dr4_ready_1"))
import seed_sweep as SS                                     # read-only


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True); ap.add_argument("--ref", required=True)
    ap.add_argument("--k", type=int, default=7); ap.add_argument("--out-manifest", required=True)
    a = ap.parse_args()
    M = json.load(open(a.manifest)); R = json.load(open(a.ref))
    b = M["builds"][a.k]
    f = SS.fit_via_pipeline_cli(REPO / b["csv"], SS.FIT_SEED + 1000)
    print(f"T1: build k = {a.k} refitted at --seed {SS.FIT_SEED + 1000}: canonical {f['canonical']['g']:.4f} +- {f['canonical']['s']:.4f} (registered seed: {b['fit']['canonical']['g']:.4f} +- {b['fit']['canonical']['s']:.4f}); "
          f"alt {f['alt']['g']:.4f} +- {f['alt']['s']:.4f} (registered: {b['fit']['alt']['g']:.4f} +- {b['fit']['alt']['s']:.4f})")
    b["fit"] = f
    Path(a.out_manifest).write_text(json.dumps(M, indent=1, default=str) + "\n")
    r0 = R["builds"][0]
    g = SS.fit_via_pipeline_cli(REPO / r0["csv"], SS.FIT_SEED)
    ok = g["stdout_sha256"] == r0["fit"]["stdout_sha256"]
    print(f"S1: the reference's own build-0 CSV ({r0['csv'].split('/')[-2]}/{r0['csv'].split('/')[-1]}) refitted at the registered seed: stdout sha256 {g['stdout_sha256'][:16]} vs reference {r0['fit']['stdout_sha256'][:16]}: "
          f"{'EQUAL' if ok else 'DIFFERENT'}; canonical {g['canonical']['g']:.4f} vs {r0['fit']['canonical']['g']:.4f}, alt {g['alt']['g']:.4f} vs {r0['fit']['alt']['g']:.4f}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
