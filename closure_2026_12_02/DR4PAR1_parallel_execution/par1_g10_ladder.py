#!/usr/bin/env python3
"""DR4PAR1 route P1L (a DEPARTURE from the frozen route list, see DEPARTURES.md D1): seed_sweep.py's --ladder fits side by side. NEW CODE.

seed_sweep.py's --jobs runs the build fits and the fit-only control side by side, but its ladder (3 post-filter rungs per build,
153 fits at K = 50) runs one fit at a time after them. This launcher runs seed_sweep.main() (imported read-only, unchanged) with
--jobs N and wraps one function of it, ladder_post_filters, for this process only:
  * at its first call (all K + 1 final CSVs exist by then) the rung CSVs of every build are written by seed_sweep's own
    ladder_rungs() and the same text expression, at the same paths, and seed_sweep's own fit_via_pipeline_cli(path, seed) is
    submitted for each to a pool of N workers;
  * each call for build k waits for build k's rung fits, then runs seed_sweep's ORIGINAL ladder_post_filters, which rewrites the
    same rung files (no fit is reading them any more) and asks fit_via_pipeline_cli for each; that name is pointed, for the
    call only, at a lookup that returns the prefetched result if the file now on disk has the sha256 the prefetched fit read and the
    seed is the same, and otherwise runs the fit itself (the original behaviour).
So every ladder value is the result of the registered argv on the same bytes at the same path; the manifest is written by
seed_sweep.py itself. Nothing else is changed.
  python3 -B par1_g10_ladder.py --jobs N -- <seed_sweep.py arguments, which must include --fit --ladder and --jobs N>
DR3 numbers are code-path tests, never results. kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, os, re, threading, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
READY = REPO / "prep_2026" / "gaia_dr4_prep" / "dr4_ready_1"


def opt(args, name, default=None):
    return args[args.index(name) + 1] if name in args else default


def main():
    argv = sys.argv[1:]
    if "--" not in argv or argv[0] != "--jobs":
        raise SystemExit("usage: par1_g10_ladder.py --jobs N -- <seed_sweep.py arguments>")
    jobs = int(argv[1])
    ss_args = argv[argv.index("--") + 1:]
    if "--fit" not in ss_args or "--ladder" not in ss_args:
        raise SystemExit("nothing to do without --fit --ladder")
    if os.environ.get("MUTATE", "").strip() == "1":
        raise SystemExit("MUTATE runs are not supported by this launcher")
    K, tag = int(opt(ss_args, "--K", 2)), opt(ss_args, "--tag", "")
    release, variant = opt(ss_args, "--release", "dr3"), opt(ss_args, "--variant", "primary")
    sfx = "_" + tag if tag else ""
    sys.path.insert(0, str(READY))
    import seed_sweep as SS                                   # read-only
    import dry_run_driver as D                                # the same module object seed_sweep.main() imports
    ext = D.extract_dir(release, variant)
    orig_ladder, orig_fit = SS.ladder_post_filters, SS.fit_via_pipeline_cli
    pool = ThreadPoolExecutor(jobs)
    pre = {}                                                  # str(path) -> (sha256 of the bytes written, seed, future)
    stats = dict(prefetched=0, served=0, refit=0, t0=None)
    lock = threading.Lock()

    def rung_path(work, name):
        return Path(work) / ("ladder_" + re.sub(r"[^0-9A-Za-z]+", "_", name) + ".csv")   # seed_sweep.ladder_post_filters' own expression

    def prefetch_all(fit_seed, stage_a_path, ruwe_max):
        stats["t0"] = time.time()
        for k in range(K + 1):
            work = D.build_dir(ext, k)
            head, rungs = SS.ladder_rungs(work / f"final{sfx}.csv", stage_a_path, ruwe_max)
            for name, sel in rungs.items():
                p = rung_path(work, name)
                text = "\n".join([",".join(head)] + [",".join(c) for c in sel]) + "\n"           # seed_sweep.ladder_post_filters' own expression
                p.write_text(text)
                pre[str(p)] = (hashlib.sha256(p.read_bytes()).hexdigest(), int(fit_seed), pool.submit(orig_fit, p, fit_seed))
                stats["prefetched"] += 1
        print(f"  [DR4PAR1 P1L] {stats['prefetched']} ladder fits submitted to {jobs} workers", flush=True)

    def lookup_fit(csv_path, seed=SS.FIT_SEED, timeout=1800):
        e = pre.get(str(csv_path))
        if e is not None and e[1] == int(seed) and hashlib.sha256(Path(csv_path).read_bytes()).hexdigest() == e[0]:
            stats["served"] += 1
            return e[2].result()
        stats["refit"] += 1
        return orig_fit(csv_path, seed, timeout)

    def ladder_parallel(csv_path, work, fit_seed=SS.FIT_SEED, stage_a_path=None, ruwe_max=1.2):
        with lock:
            if not pre:
                prefetch_all(fit_seed, stage_a_path, ruwe_max)
        for p, e in pre.items():                              # build k's rung fits must be done before the original rewrites its files
            if Path(p).parent == Path(work):
                e[2].result()
        SS.fit_via_pipeline_cli = lookup_fit
        try:
            return orig_ladder(csv_path, work, fit_seed=fit_seed, stage_a_path=stage_a_path, ruwe_max=ruwe_max)
        finally:
            SS.fit_via_pipeline_cli = orig_fit

    SS.ladder_post_filters = ladder_parallel
    sys.argv = [str(READY / "seed_sweep.py")] + ss_args
    res = SS.main()
    pool.shutdown()
    print(f"  [DR4PAR1 P1L] ladder fits prefetched {stats['prefetched']}, served from the prefetch {stats['served']}, refitted {stats['refit']}; "
          f"ladder phase {time.time() - (stats['t0'] or time.time()):.0f} s", flush=True)
    return 0 if (res or {}).get("status") == "done" else 1


if __name__ == "__main__":
    sys.exit(main())
