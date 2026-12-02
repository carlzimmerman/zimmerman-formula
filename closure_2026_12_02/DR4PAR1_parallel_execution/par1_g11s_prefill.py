#!/usr/bin/env python3
"""DR4PAR1 route P2: fill DP7's sha-keyed fit cache for step G11S with the fits run side by side (criteria FROZEN_CRITERIA.md). NEW CODE.

No frozen file is edited and nothing of DP7 / DP8 is re-implemented. This launcher runs DP8's launcher (dp8_seed_mean_release.py,
imported read-only) exactly as step G11S does, with two module attributes of DP7's dp7_seed_mean (imported read-only) re-pointed
for this pass only:
  * DP7's WORK is set to <the G11S --out-dir>/work, so every base / rung CSV is written at the very path the real G11S run will write
    it, and every fit is run on that path (the pipeline prints the path, so even each fit's stdout_sha256 is the serial one);
  * DP7's FitCache is replaced by PrefillCache: for each catalogue DP7 hands to its fitter it computes DP7's own key
    (sha256 of the bytes | 20261216 | pipeline sha prefix) and submits DP7's own fit_pipeline (the registered argv under
    /usr/bin/time -l, cwd the repo) to a pool of --jobs workers, returning a placeholder at once so the builds go on.
When every fit is back, the cache file <out-dir>/work/fit_cache.json is written in DP7's own format (json, indent 0, value = the
fit dict, written through a .tmp and renamed). DP7's per-k parts, summary json and .out of this pass carry placeholders: they go
to --prefill-dir under the name prefill_placeholder and are deleted at the end (a prefill_manifest.json is kept instead).
Then the UNMODIFIED G11S command (DP8's launcher, same arguments, --out-dir the same folder) rebuilds every catalogue and serves
every fit from the cache: DP7's FitCache returns a cached fit only for byte-identical catalogues at the same seed and pipeline,
otherwise it fits afresh, so a cache entry can save time but cannot change a number.
Run it alone, and run the real G11S only after it exits (both write the same CSV paths).
  python3 -B par1_g11s_prefill.py --jobs N --prefill-dir PDIR -- <the G11S argument list of dp8_seed_mean_release.py, with --out-dir OUT>
DR3 numbers are code-path tests, never results. kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import json, os, time, threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DP8 = REPO / "dr4_push_2026_11_05" / "DP8_release_path_wiring"
DP7 = REPO / "dr4_push_2026_11_05" / "DP7_seed_mean_check"
PLACEHOLDER = "prefill_placeholder"


def split(argv):
    if "--" not in argv:
        raise SystemExit("usage: par1_g11s_prefill.py --jobs N --prefill-dir PDIR -- <G11S arguments of dp8_seed_mean_release.py>")
    i = argv.index("--")
    own, rest = argv[:i], argv[i + 1:]
    jobs, pdir = None, None
    j = 0
    while j < len(own):
        if own[j] == "--jobs":
            jobs = int(own[j + 1]); j += 2
        elif own[j] == "--prefill-dir":
            pdir = own[j + 1]; j += 2
        else:
            raise SystemExit(f"unknown option {own[j]}")
    if not jobs or not pdir:
        raise SystemExit("--jobs and --prefill-dir are required")
    if "--no-fit-cache" in rest:
        raise SystemExit("--no-fit-cache: the G11S run would not read the cache; nothing to prefill")
    if "--fit-path" not in rest or rest[rest.index("--fit-path") + 1] != "pipeline":
        raise SystemExit("only --fit-path pipeline uses the fit cache")
    if "--out-dir" not in rest or "--out" not in rest:
        raise SystemExit("the G11S arguments need --out-dir and --out")
    out_dir = Path(rest[rest.index("--out-dir") + 1]).resolve()
    dp8_args = list(rest)
    dp8_args[dp8_args.index("--out-dir") + 1] = str(Path(pdir).resolve())
    dp8_args[dp8_args.index("--out") + 1] = PLACEHOLDER
    return jobs, Path(pdir).resolve(), out_dir, dp8_args


def main():
    jobs, pdir, out_dir, dp8_args = split(sys.argv[1:])
    t0 = time.time()
    sys.path.insert(0, str(DP8))
    import dp8_seed_mean_release as L8                  # read-only; it saves the socket functions at import (as on the day)
    sys.path.insert(0, str(DP7))
    import dp7_seed_mean as S7                          # read-only; DP8's main() imports this same module object
    out_dir.mkdir(parents=True, exist_ok=True)
    pdir.mkdir(parents=True, exist_ok=True)
    for p in (pdir / "parts").glob(f"{PLACEHOLDER}_k*.json"):  # our own placeholders from an earlier pass: never resumed
        p.unlink()
    work = out_dir / "work"
    cache_path = work / "fit_cache.json"
    fit_pipeline = S7.fit_pipeline                      # DP7's own registered fit call
    pool = ThreadPoolExecutor(jobs)
    lock = threading.Lock()
    state = dict(have={}, submitted={}, order=[])

    class PrefillCache:
        def __init__(self, path, enabled=True):
            if Path(path) != cache_path:
                raise RuntimeError(f"unexpected cache path {path}")
            if not enabled:
                raise RuntimeError("fit cache disabled")
            self.path = cache_path
            state["have"] = json.loads(cache_path.read_text()) if cache_path.exists() else {}

        def fit(self, csv_path, csv_bytes):
            key = f"{S7.sha256(csv_bytes)}|{S7.FIT_SEED}|{S7.PIPE_SHA[:16]}"
            with lock:
                if key not in state["have"] and key not in state["submitted"]:
                    state["submitted"][key] = pool.submit(fit_pipeline, Path(csv_path))
                    state["order"].append(dict(key=key, csv=str(Path(csv_path).relative_to(REPO)) if Path(csv_path).is_relative_to(REPO) else Path(csv_path).name,
                                               t_submit=round(time.time() - t0, 1)))
            ph = {fo: dict(g=0.0, s=1.0, chi2_bin=0.0, bins=0, kappa=1.0) for fo in S7.FOOTS}
            ph.update(self_test_passed=True, self_test_line=None, seed=S7.FIT_SEED, stdout_sha256=None, rss_gb=None, time_real_s=None, wall_s=None, cached=False)
            return ph

    orig_main = S7.main

    def main_prefill():
        S7.WORK = work                                  # DP8 pointed it at --prefill-dir/work; the real run uses <out-dir>/work
        S7.FitCache = PrefillCache
        return orig_main()

    S7.main = main_prefill
    rc = L8.main(dp8_args)
    t_builds = time.time() - t0
    S7.main = orig_main
    errors = {}
    for key, fut in state["submitted"].items():
        try:
            f = fut.result()
            state["have"][key] = {k: v for k, v in f.items() if k != "cached"}
        except Exception as exc:                       # a failed fit is left out: the real G11S run fits it itself
            errors[key] = f"{type(exc).__name__}: {str(exc)[:300]}"
    pool.shutdown()
    tmp = cache_path.with_suffix(".tmp")
    tmp.write_text(json.dumps(state["have"], indent=0))
    tmp.replace(cache_path)
    removed = []
    for p in list((pdir / "parts").glob(f"{PLACEHOLDER}_k*.json")) + [pdir / f"{PLACEHOLDER}.json", pdir / f"{PLACEHOLDER}.out"]:
        if p.exists():
            p.unlink(); removed.append(p.name)
    rss = [v.get("rss_gb") for v in state["have"].values() if v.get("rss_gb")]
    man = dict(route="DR4PAR1 P2 (fit-cache prefill for G11S)", dp8_exit_code=rc, jobs=jobs, cache=str(cache_path.relative_to(REPO)) if cache_path.is_relative_to(REPO) else cache_path.name,
               n_submitted=len(state["submitted"]), n_in_cache=len(state["have"]), errors=errors, seconds_builds_phase=round(t_builds, 1), seconds_total=round(time.time() - t0, 1),
               fit_rss_gb_max=(max(rss) if rss else None), fits=state["order"], placeholder_files_removed=len(removed),
               note="placeholder parts and summary of this pass were removed; only the cache and this manifest are kept. Run the unmodified G11S command next.")
    (pdir / "prefill_manifest.json").write_text(json.dumps(man, indent=1) + "\n")
    print(f"PREFILL done: {len(state['submitted'])} fits submitted, {len(state['have'])} entries in {cache_path.name}, errors {len(errors)}; "
          f"builds phase {t_builds:.0f} s, total {time.time() - t0:.0f} s; DP8 exit {rc}", flush=True)
    return 0 if (rc == 0 and not errors) else 1


if __name__ == "__main__":
    sys.exit(main())
