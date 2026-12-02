#!/usr/bin/env python3
"""VET1 rows (FROZEN_CRITERIA.md sections 2-5): information-only veto rows beside the sealed DR4 wide-binary scorer.

For each footing separately (a0 9.36e-11 canonical, 1.13e-10 alt; never pooled) the frozen pipeline's own fit
(prep_2026/gaia_dr4_prep/wide_binary_pipeline.py, sha256 7c884e0e..., run unchanged through its --catalog path) is run on
subsets of a catalogue CSV:
  P    the catalogue                                      (reference)
  V1   P minus every pair with either star vetoed by V1   (shift against P)
  V2c  P restricted to pairs where both stars have rv_nb_transits >= 10   (control; no shift)
  V2   V2c minus every pair with either star vetoed by V2 (shift against V2c)
  V12  P minus every pair vetoed by V1 or by V2           (shift against P)
A row with < 1,000 pairs or a failed fit is NOT EVALUABLE with its N. Shifts are in units of the reference's sigma_fit
and are read with the section 5 words only. VET1 has no verdict weight for any theory; nothing here changes, gates or
replaces the headline. kappa = 1/2 FITTED; footings never pooled.

  python3 -B vet1_rows.py --catalog CAT.csv --columns STARS.csv --spec vet1_spec_dr4.json --work-dir DIR [--label L]
STARS.csv: per-star columns written by vet1_fetch.py (header 'source_id' then '<table>.<column>' names).
How the pipeline is run: a child process loads the pipeline file by path (no edit, sha256 checked), wraps its
run_fit only to record the returned (gamma-hat, sigma_fit) of the two 'catalog [a0 ...]' fits, and calls its main()
with argv ['--catalog', SUBSET.csv]. Every number is computed by the pipeline's own code, same seed, same RNG stream.
Twins: VET1_MUTATE=1 inverts V2's '>' on rv_renormalised_gof to '<='; VET1_MUTATE=2 removes a pair only when BOTH
stars are vetoed.
"""
import sys
sys.dont_write_bytecode = True
import socket


class _NoNet(socket.socket):
    def __init__(self, *a, **k):
        raise RuntimeError("VET1 socket guard: no network from vet1_rows.py")


socket.socket = _NoNet
socket.create_connection = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("VET1 socket guard"))

import argparse, csv, hashlib, io, json, math, os, subprocess, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PIPE = REPO / "prep_2026" / "gaia_dr4_prep" / "wide_binary_pipeline.py"
PIPE_SHA = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
FOOTINGS = (("canonical", "catalog [a0 canonical]"), ("alt", "catalog [a0 alt footing]"))
NMIN = 1000
LINE = 2.0
MUTATE = int(os.environ.get("VET1_MUTATE", "0") or 0)
WORDS = {"down": "Consistent with contamination", "none": "No contamination signal from this veto",
         "up": "Veto raises gamma-hat"}
BUSY = ("build_catalog.py", "wide_binary_pipeline.py", "seed_sweep.py", "nss_off_rung.py")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


# ---------------------------------------------------------------- pure rules (tested offline)

def fnum(v):
    if v is None: return float("nan")
    if isinstance(v, (int, float)): return float(v)
    s = str(v).strip()
    if s == "" or s.lower() in ("nan", "null", "none", "--"): return float("nan")
    if s.lower() == "true": return 1.0
    if s.lower() == "false": return 0.0
    return float(s)


def cond(row, c):
    col, op, val = c
    x = fnum(row.get(col))
    if op == "is_true": return x == 1.0
    if op == "nonzero": return math.isfinite(x) and x != 0.0
    if not math.isfinite(x): return False                     # null never meets a threshold
    return {">": x > val, ">=": x >= val, "<": x < val, "<=": x <= val, "==": x == val, "!=": x != val}[op]


def v1_veto(row, reading):
    """reading: the spec's chosen V1 reading dict (any_of: list of all_of clause lists)."""
    return any(all(cond(row, c) for c in clause) for clause in reading["any_of"])


def v2_cols(spec):
    v = spec["v2"]; t = v["table"]
    return f"{t}.{v['nb_transits']}", f"{t}.{v['renormalised_gof']}", f"{t}.{v['chisq_pvalue']}"


def v2_seen(row, spec):
    """V2c eligibility of one star: rv_nb_transits >= 10."""
    nb = fnum(row.get(v2_cols(spec)[0]))
    return math.isfinite(nb) and nb >= 10


def v2_veto(row, spec):
    nbc, gofc, pc = v2_cols(spec)
    nb, gof, p = fnum(row.get(nbc)), fnum(row.get(gofc)), fnum(row.get(pc))
    if not (math.isfinite(nb) and nb >= 10): return False
    if not math.isfinite(gof): return False
    g_ok = (gof <= 4) if MUTATE == 1 else (gof > 4)            # twin 1 inverts '>'
    if not g_ok: return False
    rule = spec["v2"]["rule"]
    if rule == "two_condition": return True
    if rule != "three_condition": raise ValueError(f"unknown V2 rule {rule}")
    return math.isfinite(p) and p <= 0.01


def pair_removed(f1, f2):
    return (f1 and f2) if MUTATE == 2 else (f1 or f2)          # twin 2: both instead of either


def shift_word(shift):
    if not math.isfinite(shift): return None
    if shift <= -LINE: return WORDS["down"]
    if shift >= LINE: return WORDS["up"]
    return WORDS["none"]


def row_masks(pairs, stars, spec):
    """pairs: list of (sid1, sid2). stars: {sid: row dict}. Returns {row: [bool keep per pair]} and per-star counts."""
    rd = spec["v1"].get("reading")
    v1r = spec["v1"]["readings"].get(rd) if rd else None
    v1_on = bool(v1r and v1r.get("any_of"))
    empty = {}
    s1 = {s: v1_veto(stars.get(s, empty), v1r) for p in pairs for s in p} if v1_on else None
    s2 = {s: v2_veto(stars.get(s, empty), spec) for p in pairs for s in p}
    sc = {s: v2_seen(stars.get(s, empty), spec) for p in pairs for s in p}
    m = {"P": [True] * len(pairs)}
    m["V2c"] = [sc[a] and sc[b] for a, b in pairs]
    m["V2"] = [c and not pair_removed(s2[a], s2[b]) for c, (a, b) in zip(m["V2c"], pairs)]
    if v1_on:
        m["V1"] = [not pair_removed(s1[a], s1[b]) for a, b in pairs]
        m["V12"] = [not (pair_removed(s1[a], s1[b]) or pair_removed(s2[a], s2[b])) for a, b in pairs]
    counts = dict(stars_in_catalogue=len(s2), v2_vetoed_stars=sum(s2.values()), v2_seen_stars=sum(sc.values()),
                  v1_vetoed_stars=(sum(s1.values()) if v1_on else None), v1_reading=rd)
    return m, counts


REFS = {"V1": "P", "V12": "P", "V2": "V2c"}
ORDER = ("P", "V1", "V2c", "V2", "V12")


# ---------------------------------------------------------------- the pipeline fit (child process)

def child_fit(subset, out_json):
    if sha(PIPE) != PIPE_SHA:
        json.dump({"error": f"pipeline sha256 {sha(PIPE)} != frozen {PIPE_SHA}"}, open(out_json, "w")); return 2
    import importlib.util
    sp = importlib.util.spec_from_file_location("wide_binary_pipeline_frozen", str(PIPE))
    mod = importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
    rec = {}
    orig = mod.run_fit
    def recording_run_fit(data_logy, data_vt, m, rng, label, kap_note=""):
        r = orig(data_logy, data_vt, m, rng, label, kap_note)
        rec.setdefault(label, []).append([float(r[0]), float(r[1]), int(len(data_vt))])
        return r
    mod.run_fit = recording_run_fit
    sys.argv = [str(PIPE), "--catalog", str(subset)]
    code = None
    try:
        mod.main()
    except SystemExit as e:
        code = e.code
    json.dump({"fits": rec, "pipeline_exit": code, "pipeline_sha256": PIPE_SHA, "subset": str(subset),
               "subset_sha256": sha(subset)}, open(out_json, "w"), indent=1)
    return 0


def busy_jobs():
    out = subprocess.run(["ps", "-axo", "pid=,rss=,command="], capture_output=True, text=True).stdout
    me = {os.getpid(), os.getppid()}
    hits = []
    for ln in out.splitlines():
        parts = ln.split(None, 2)
        if len(parts) < 3: continue
        pid, rss, cmd = int(parts[0]), int(parts[1]), parts[2]
        if pid in me or "vet1_" in cmd or "test_vet1" in cmd: continue
        if "python" in cmd.lower() and (rss > 2_000_000 or any(b in cmd for b in BUSY)):
            hits.append(f"pid {pid} rss {rss // 1024} MB {cmd[:90]}")
    return hits


FIT_GATE = os.environ.get("VET1_FIT_GATE", "release-window")


def release_window():
    """True only while a 'dr4_release_day.sh --run' wrapper is alive AND its python child is fetch_extract_dr4.py:
    the wrapper checks its 2 GB guard only at start, so the next guard check is >= 10 minutes away (coordinator's rule,
    2026-12-02, after a VET1 fit tripped the guard at 12:36:56Z). Never true while the loop sleeps between wrappers."""
    out = subprocess.run(["ps", "-axo", "pid=,ppid=,command="], capture_output=True, text=True).stdout
    procs = []
    for ln in out.splitlines():
        parts = ln.split(None, 2)
        if len(parts) == 3: procs.append((int(parts[0]), int(parts[1]), parts[2]))
    wrappers = {pid for pid, _, cmd in procs if "dr4_release_day.sh" in cmd and "--run" in cmd}
    return any(pp in wrappers and "python" in cmd and "fetch_extract_dr4.py" in cmd for _, pp, cmd in procs)


def fit_may_start():
    """(ok, why). Gate 'release-window' (default): no heavy job AND inside a release-wrapper fetch window.
    Gate 'idle' (VET1_FIT_GATE=idle; only once the release-day loop has ended for good): no heavy job."""
    b = busy_jobs()
    if b: return False, f"other heavy job(s) live: {b}"
    if FIT_GATE == "idle": return True, "idle gate"
    if not release_window(): return False, "no 'dr4_release_day.sh --run' with a fetch_extract_dr4.py child alive"
    return True, "inside a release-wrapper fetch window"


def run_fit_on(subset, log, wait_s=30):
    while True:
        ok, why = fit_may_start()
        if ok: break
        log(f"  waiting {wait_s} s before this fit: {why}")
        time.sleep(wait_s)
    out = Path(str(subset) + ".fit.json"); plog = Path(str(subset) + ".pipeline.log")
    t0 = time.time()
    with open(plog, "w") as fh:
        r = subprocess.run(["nice", "-n", "15", sys.executable, "-B", str(Path(__file__).resolve()), "--_child-fit",
                            str(subset), "--_child-out", str(out)], stdout=fh, stderr=subprocess.STDOUT,
                           env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    dt = time.time() - t0
    if r.returncode != 0 or not out.exists():
        return {"error": f"child exit {r.returncode}", "seconds": dt}
    d = json.load(open(out)); d["seconds"] = dt; d["log"] = plog.name
    return d


# ---------------------------------------------------------------- driver

def line_end(path):
    """The catalogue's own line terminator, so a subset that keeps every pair is byte-identical to the input."""
    with open(path, "rb") as fh:
        first = fh.readline()
    return "\r\n" if first.endswith(b"\r\n") else "\n"


def read_catalogue(path):
    with open(path, newline="") as fh:
        rd = csv.reader(fh); header = next(rd); rows = list(rd)
    i1, i2 = header.index("source_id1"), header.index("source_id2")
    return header, rows, [(int(r[i1]), int(r[i2])) for r in rows]


def read_stars(path):
    if path is None: return {}
    with open(path, newline="") as fh:
        return {int(r["source_id"]): r for r in csv.DictReader(fh)}


def write_subset(header, rows, keep, path, eol="\n"):
    buf = io.StringIO(); w = csv.writer(buf, lineterminator=eol)
    w.writerow(header)
    for r, k in zip(rows, keep):
        if k: w.writerow(r)
    with open(path, "w", newline="") as fh:
        fh.write(buf.getvalue())


def evaluate(header, rows, pairs, stars, spec, work, log, cache=True, eol="\n"):
    masks, counts = row_masks(pairs, stars, spec)
    work.mkdir(parents=True, exist_ok=True)
    res, done = {}, {}
    for name in ORDER:
        if name not in masks:
            res[name] = {"status": "NOT RUN", "why": f"V1 reading not set ({spec['v1'].get('status')})"}; continue
        keep = masks[name]; n = sum(keep)
        removed = (len(pairs) - n) if name != "V2" else (sum(masks["V2c"]) - n)
        r = {"N": n, "removed": removed}
        if n < NMIN:
            r["status"] = "NOT EVALUABLE"; r["why"] = f"N = {n} < {NMIN}"; res[name] = r; continue
        sub = work / f"subset_{name}.csv"
        write_subset(header, rows, keep, sub, eol)
        key = sha(sub)
        if cache and key in done:
            fit = done[key]; r["fit_reused_from"] = fit["_row"]
        else:
            log(f"  fitting row {name} (N = {n}) ...")
            fit = run_fit_on(sub, log); fit["_row"] = name; done[key] = fit
        r["subset_sha256"] = key
        r["seconds"] = fit.get("seconds")
        if "error" in fit:
            r["status"] = "NOT EVALUABLE"; r["why"] = f"fit failed: {fit['error']}"; res[name] = r; continue
        for fn, label in FOOTINGS:
            got = fit["fits"].get(label)
            if not got or not all(math.isfinite(x) for x in got[0][:2]):
                r[fn] = {"status": "NOT EVALUABLE", "why": "fit failed"}; continue
            g, sg, nf = got[0]
            r[fn] = {"gamma_hat": g, "sigma_fit": sg, "n_fit": nf}
        r["status"] = "OK"; res[name] = r
    for name, ref in REFS.items():
        r, q = res.get(name, {}), res.get(ref, {})
        if r.get("status") != "OK": continue
        for fn, _ in FOOTINGS:
            a, b = r.get(fn, {}), q.get(fn, {})
            if q.get("status") != "OK" or "gamma_hat" not in a or "gamma_hat" not in b:
                a["shift"] = None; a["word"] = f"no shift: reference {ref} NOT EVALUABLE"; continue
            s = (a["gamma_hat"] - b["gamma_hat"]) / b["sigma_fit"]
            a["shift"] = s; a["word"] = shift_word(s); a["reference"] = ref
    return res, counts


def report(res, counts, log):
    for name in ORDER:
        r = res[name]
        if r["status"] == "NOT RUN":
            log(f"  {name:4s} NOT RUN ({r['why']})"); continue
        if r["status"] == "NOT EVALUABLE":
            log(f"  {name:4s} NOT EVALUABLE  N = {r['N']} (pairs removed {r['removed']}; {r['why']})"); continue
        for fn, _ in FOOTINGS:
            a = r[fn]
            if "gamma_hat" not in a:
                log(f"  {name:4s} [{fn:9s}] NOT EVALUABLE  N = {r['N']} ({a.get('why')})"); continue
            tail = ""
            if name in REFS:
                tail = (f"; shift vs {REFS[name]} = {a['shift']:+.3f} sigma_fit({REFS[name]}) -> {a['word']}"
                        if a.get("shift") is not None else f"; {a['word']}")
            elif name == "V2c":
                tail = "; control row for V2 (no shift)"
            else:
                tail = "; reference row"
            log(f"  {name:4s} [{fn:9s}] N = {r['N']}, pairs removed {r['removed']}, gamma-hat = {a['gamma_hat']:.4f} "
                f"+- {a['sigma_fit']:.5f}{tail}")
    log(f"  per-star counts: {json.dumps(counts)}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog"); ap.add_argument("--columns"); ap.add_argument("--spec")
    ap.add_argument("--work-dir"); ap.add_argument("--label", default=""); ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--json-out"); ap.add_argument("--v1-reading", default=None,
                                                    help="override spec v1.reading (tests only; DR4 reads the spec)")
    ap.add_argument("--_child-fit"); ap.add_argument("--_child-out")
    a = ap.parse_args(argv)
    if a._child_fit: return child_fit(a._child_fit, a._child_out)
    spec = json.load(open(a.spec))
    if a.v1_reading is not None: spec["v1"]["reading"] = a.v1_reading
    L = []
    def log(s=""): print(s, flush=True); L.append(str(s))
    log(f"VET1 rows {a.label}  (FROZEN_CRITERIA.md; information only, no verdict weight for any theory)")
    log("kappa = 1/2 FITTED; footings never pooled (a0 9.36e-11 canonical, 1.13e-10 alt). Nothing here changes the headline.")
    if MUTATE: log(f"*** TWIN VET1_MUTATE={MUTATE} ***")
    log(f"pipeline {PIPE.relative_to(REPO)} sha256 {sha(PIPE)} ({'frozen OK' if sha(PIPE) == PIPE_SHA else 'MISMATCH'})")
    if sha(PIPE) != PIPE_SHA: return 2
    header, rows, pairs = read_catalogue(a.catalog); stars = read_stars(a.columns)
    log(f"catalogue {Path(a.catalog).name} sha256 {sha(a.catalog)[:16]}  pairs {len(pairs)};  per-star file "
        f"{Path(a.columns).name if a.columns else '-'} ({len(stars)} stars)")
    log(f"V2 rule {spec['v2']['rule']} from {spec['v2']['table']}; V1 reading {spec['v1'].get('reading')} "
        f"({spec['v1'].get('status') if not spec['v1'].get('reading') else 'set'})")
    res, counts = evaluate(header, rows, pairs, stars, spec, Path(a.work_dir), log, cache=not a.no_cache,
                           eol=line_end(a.catalog))
    report(res, counts, log)
    if a.json_out:
        json.dump(dict(label=a.label, results=res, counts=counts, mutate=MUTATE, spec_v2=spec["v2"],
                       v1_reading=spec["v1"].get("reading")), open(a.json_out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
