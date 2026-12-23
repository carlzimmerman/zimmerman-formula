#!/usr/bin/env python3
"""MBF7 nphi 16 check (FROZEN_LINES.md, POST HOC): rerun MBF7's two production wide-binary runs in the single-stream
reading with the host stream at nphi 16, with MBF7's solver unchanged.

Usage: python3 run_nphi16.py canonical|alt
MBF7's mbf7_run.py is loaded from ../MBF7_circular_numerics after its sha256 sums (and mbf7_core.py's) are checked;
only its output folder is pointed here (module global HERE, read when it writes runs/<tag>.json). The arguments are
the stored arguments of the production run with nphi 8 -> 16 and wallcap 5400 -> 21600; the script asserts that
nothing else differs. Information only; adopts nothing; moves no gate word; footings never pooled.
"""
import glob, hashlib, importlib.util, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.join(HERE, "..", "MBF7_circular_numerics")
SHA = {
    "mbf7_run.py": "c8d1071260532fe3e982248d2468250760285dd0e1e5a2030ac227ef83c037fb",
    "mbf7_core.py": "a32d119d6c814271ad614e690cde0d2b46ec280dd11b57bea9096ebd2557cb0d",
}
CHANGE = {"nphi": 16, "wallcap": 21600.0}


def check_sums():
    for f, want in SHA.items():
        got = hashlib.sha256(open(os.path.join(LANE, f), "rb").read()).hexdigest()
        if got != want:
            sys.exit(f"sha256 of {f} is {got}, not the frozen {want}")


def production(fo):
    pat = os.path.join(LANE, "runs", f"WB_{fo}_SS_P1C1K1_*_stcirc_*_xlo_np8_rout2000_corepass.json")
    fs = glob.glob(pat)
    if len(fs) != 1:
        sys.exit(f"production run for {fo}: {fs}")
    return fs[0], json.load(open(fs[0]))["args"]


def argv_of(a):
    # the same conversion as ../MBF7_circular_numerics/mbf7_batch.py argv_of
    out = []
    for k, v in a.items():
        if isinstance(v, list):
            out += [f"--{k}"] + [repr(float(x)) for x in v]
        else:
            out += [f"--{k}", repr(float(v)) if isinstance(v, float) else str(v)]
    return out


def main(fo):
    if os.environ.get("MBF7_MUTATE", "0") != "0":
        sys.exit("MBF7_MUTATE must be unset")
    check_sums()
    src, args = production(fo)
    new = dict(args, **CHANGE)
    changed = sorted(k for k in set(args) | set(new) if args.get(k) != new.get(k))
    assert changed == sorted(CHANGE), changed
    assert args["nphi"] == 8 and args["wallcap"] == 5400.0 and args["stream"] == "circ" and args["reading"] == "SS"
    assert args["core"] == "pass" and args["tend"] == 1.5 and not args.get("retry", 0)
    sp = importlib.util.spec_from_file_location("mbf7_run", os.path.join(LANE, "mbf7_run.py"))
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    m.HERE = HERE      # run() writes to os.path.join(HERE, "runs"); nothing else reads HERE
    a = m.parser().parse_args(argv_of(new))
    print("from", os.path.basename(src), "changed:", changed, flush=True)
    o = m.run(a)
    print(o.get("tag"), "stop", o.get("stop_reason"), "breakdown", o.get("breakdown"), "runtime", o.get("runtime_s"),
          flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
