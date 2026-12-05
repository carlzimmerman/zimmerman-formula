#!/usr/bin/env python3
"""DR4TS3 mock skies for one eccentricity law and one sample (criteria FROZEN_CRITERIA.md, b017deb89a). No data vtilde is read.
  caffeinate -i nice -n 17 python3 -I -B ts3_skies.py --k0                 (check K0: pools bit for bit)
  caffeinate -i nice -n 17 python3 -I -B ts3_skies.py --law thermal --sample U
  caffeinate -i nice -n 17 python3 -I -B ts3_skies.py --ka0                (check KA0: thermal skies = DR4TS2's)
One part file per sky in work/parts/ (float32 vtilde; tmp then rename; reruns skip finished parts). SIGTERM exits cleanly.
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, ast, json, os, signal, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts3_lib as Y  # noqa: E402
sys.path.pop(0)
EC1 = os.path.join(Y.ROOT, "closure_2026_12_03", "DR4EC1_eccentricity_law_from_angles", "ec1_run.py")


def ec1_pool_fn():
    """DR4EC1's orbit_pool_alpha, its source extracted from ec1_run.py and executed alone (no other line of ec1_run runs)."""
    src = open(EC1).read()
    tree = ast.parse(src)
    fn = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "orbit_pool_alpha"][0]
    ns = {"np": np}
    exec(compile(ast.Module(body=[fn], type_ignores=[]), EC1, "exec"), ns)
    return ns["orbit_pool_alpha"]


def k0():
    res = {}
    a = Y.pool_for(1.0, 200_000, 4711)
    b = Y.nz.orbit_pool(200_000, np.random.default_rng(4711))
    res["thermal_vs_nz"] = all(np.array_equal(a[k], b[k]) for k in b)
    f = ec1_pool_fn()
    a = Y.pool_for(1.371, 200_000, 4711)
    b = f(200_000, np.random.default_rng(4711), 1.371)
    res["central_vs_ec1"] = all(np.array_equal(a[k], b[k]) for k in a)
    a = Y.pool_for(1.0, 200_000, 4711, )
    b = f(200_000, np.random.default_rng(4711), 1.0)
    res["thermal_vs_ec1"] = all(np.array_equal(a[k], b[k]) for k in a)
    a = Y.pool_for(0.0, 200_000, 4711)
    b = Y.X.L.SX.orbit_pool_x(200_000, np.random.default_rng(4711), ecc="flat")
    res["flat_vs_sx1"] = all(np.array_equal(a[k], b[k]) for k in b)
    res["pass"] = bool(res["thermal_vs_nz"] and res["central_vs_ec1"] and res["thermal_vs_ec1"] and res["flat_vs_sx1"])
    res["maxrss_gb"] = Y.maxrss_gb()
    print(f"K0 pools bit for bit: {res}", flush=True)
    json.dump(res, open(os.path.join(Y.HERE, "ts3_k0.json"), "w"), indent=1)
    if not res["pass"]:
        raise SystemExit("K0 failed: lane stops")


def ka0():
    """every thermal sky against DR4TS2's saved sky (float32 vtilde), bit for bit."""
    tp = os.path.join(Y.TS2, "work", "parts")
    n2 = {"REF": 32, "N": 24, "C": 24, "HI": 12, "LO": 12, "K10": 12, "TP6c": 12, "TP6a": 12, "BLc": 12, "BLa": 12}
    eq = tot = 0
    bad = []
    for t in Y.TAGS:
        for fam, nk in Y.FAMS3.items():
            for k in range(nk):
                mine = np.load(Y.part_path("thermal", t, fam, k))
                p = os.path.join(tp, f"{t}_{fam}_{k:03d}.npz") if k < n2[fam] else os.path.join(tp, f"{t}_x{fam}_{k:03d}.npz")
                theirs = np.load(p)["vt"]
                tot += 1
                if np.array_equal(mine, theirs):
                    eq += 1
                else:
                    bad.append((t, fam, k))
    res = dict(equal=eq, total=tot, bad=bad[:20], pass_=eq == tot)
    print(f"KA0 thermal skies = DR4TS2's saved skies: {eq}/{tot}: {'PASS' if eq == tot else 'FAIL'}", flush=True)
    json.dump(res, open(os.path.join(Y.HERE, "ts3_ka0_skies.json"), "w"), indent=1)
    if eq != tot:
        raise SystemExit("KA0 failed: lane stops")


def run(law, t):
    t0 = time.time()
    Y.guard(f"skies {law} {t}")
    os.makedirs(Y.PARTS, exist_ok=True)
    sm = Y.load_sample(t)
    pool = Y.pool_for(Y.LAWS[law])
    _, GLs = Y.gl_of(sm, pool)
    del sm
    Y.T.model(); Y.CM.a5()
    Y.X.install_hook()
    n = 0
    for fam in Y.FAM_ORDER:
        for k in range(Y.FAMS3[fam]):
            p = Y.part_path(law, t, fam, k)
            if os.path.exists(p):
                continue
            o, u = Y.make_sky(GLs, t, fam, k)
            tmp = p + ".tmp.npy"
            np.save(tmp, o["vt"].astype(np.float32))
            os.replace(tmp, p)
            n += 1
            if n % 40 == 0 and Y.free_gb() < 154.0:
                raise SystemExit("free disk below 154 GB: paused; tell the coordinator")
    line = f"skies law {law} (alpha {Y.LAWS[law]}) sample {t}: {n} new; wall {time.time() - t0:.0f} s; max resident {Y.maxrss_gb():.2f} GB"
    print(line, flush=True)
    with open(os.path.join(Y.WORK, "skies_runs.log"), "a") as f:
        f.write(line + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--law"); ap.add_argument("--sample"); ap.add_argument("--k0", action="store_true"); ap.add_argument("--ka0", action="store_true")
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, Y.on_sigterm)
    if a.k0:
        Y.guard("k0"); k0()
    elif a.ka0:
        ka0()
    else:
        run(a.law, a.sample)


if __name__ == "__main__":
    main()
