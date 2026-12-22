#!/usr/bin/env python3
"""MBF7 batch: the job list of CANDIDATES.md in its priority order, run at most --max at a time, each a single
nice'd process with one thread. A job whose output (runs/<tag>.json) exists is skipped. Prints nothing physical.

  python3 mbf7_batch.py --list            the job list with tags
  python3 mbf7_batch.py --max 4           run the queue
  python3 mbf7_batch.py --only CC3,MUT    run only these groups
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
MBF5 = os.path.join(HERE, "..", "MBF5_hosted_numerics")
SYS = json.load(open(os.path.join(HERE, "mbf7_systems.json")))


def mbf5_W(name, fo):
    pat = os.path.join(MBF5, "runs", f"{name}_{fo}_both_SS_efe_sp1_xe*_xlo_rout2000_corepass.json")
    fs = [f for f in glob.glob(pat) if not f.endswith("_long.json")]
    if len(fs) != 1:
        raise SystemExit(f"MBF5 SS-both run for {name} {fo}: {fs}")
    d = json.load(open(fs[0]))
    return d["args"]["W"], d["args"]["rgr"]


def base(name, fo):
    d = SYS["systems"][f"{name}|{fo}"]
    a = dict(name=name, footing=fo, kind=d["kind"], xe=d["xe"], rhoG=d["rhoG_scaled"], rin=d["rin"],
             rgr=d["rgr_scaled"], res="xlo", nphi=8, rout=2000)
    if d["kind"] == "plummer":
        a["plummer_a"] = d["a_scaled"]
    return a, d


def tf_c5_max(d):
    return max(v["tf_c5"] for v in d["tf"].values())


def job(group, a, env=None):
    return dict(group=group, args=a, env=env or {})


def jobs():
    J = []
    names = ["WB", "Pal4", "Pal3", "Draco"]
    fos = ["canonical", "alt"]
    # ---- C-C3 held at rest (Omega 0, push off, stream off, 3-D) and the mutation twins
    for name, fo, tend in (("WB", "canonical", 10), ("Pal4", "canonical", 40), ("WB", "alt", 10), ("Pal4", "alt", 40)):
        a, d = base(name, fo)
        a.update(push=0, Omega=0.0, C=0, K=0, stream="off", W=0.0, reading="MS", tend=tend,
                 dtout=(0.25 if name == "WB" else 1.0), autostop=0, tagx="CC3")
        J.append(job("CC3", a))
        if fo == "canonical":
            J.append(job("MUT", dict(a, tend=(4 if name == "WB" else 16), wallcap=1800), {"MBF7_MUTATE": "1"}))
    # ---- C-C1 rotation off at nphi = 1 (MBF5's own lengths) and nphi = 8 (the circular runs' carrier)
    for fo in fos:
        for name in names:
            a, d = base(name, fo)
            pt = d["kind"] == "point"
            J.append(job("CC1", dict(a, nphi=1, push=1, Omega=0.0, C=0, K=0, stream="plunge", W=0.0, reading="MS",
                                     tend=(30 if pt else 60), dtout=(0.25 if pt else 1.0), autostop=0, tagx="CC1")))
    for fo in fos:
        for name in names:
            a, d = base(name, fo)
            pt = d["kind"] == "point"
            W5, rgr5 = mbf5_W(name, fo)
            J.append(job("CC1", dict(a, nphi=1, push=1, Omega=0.0, C=0, K=0, stream="plunge", W=W5, reading="SS",
                                     core="pass", rgr=rgr5, tend=(1.5 if pt else 12), dtout=(0.05 if pt else 0.5),
                                     dtf_cap=0.5 / W5, autostop=0, tagx="CC1")))
    for name, tend in (("WB", 20), ("Pal4", 60)):
        a, d = base(name, "canonical")
        J.append(job("CC1", dict(a, push=1, Omega=0.0, C=0, K=0, stream="plunge", W=0.0, reading="MS", tend=tend,
                                 dtout=(0.25 if name == "WB" else 1.0), autostop=0, tagx="CC1")))
    # ---- physical rate, effect (ii) (stream off; MS and SS are the same problem here)
    for fo in fos:
        for name in names:
            a, d = base(name, fo)
            pt = d["kind"] == "point"
            tfm = tf_c5_max(d)
            J.append(job("PHYS", dict(a, push=1, Omega=d["Omega_scaled"], C=1, K=1, stream="off", W=0.0, reading="MS",
                                      tend=(20 if pt else 5 * tfm), dtout=(0.25 if pt else 1.0), tf_plunge=tfm,
                                      autostop=(0 if pt else 1))))
    # ---- physical rate, SS reading, both effects (the host's charge streams past at W = Omega R_GC)
    for fo in fos:
        for name in names:
            a, d = base(name, fo)
            pt = d["kind"] == "point"
            W = d["W_scaled"]
            J.append(job("SSB", dict(a, push=1, Omega=d["Omega_scaled"], C=1, K=1, stream="circ", W=W, reading="SS",
                                     core="pass", tend=(1.5 if pt else 12), dtout=(0.05 if pt else 0.5),
                                     dtf_cap=0.5 / W, autostop=0)))
    # ---- boost scan (information): P_b = N t_f(plunge), push g_ext, R0_b = g_ext / Omega_b^2, stream off
    for key in ("WB|N6", "WB|N2", "Pal4|N6", "Pal4|N2", "WB|N20", "Pal4|N20"):
        b = SYS["boost"][key]
        name = key.split("|")[0]
        a, d = base(name, "canonical")
        pt = d["kind"] == "point"
        tend = 3 * b["P_b"]
        if pt and b["N"] == 20:
            tend = 20.0                        # half a P_b (10 plunge t_f): the budget (CANDIDATES: WB N = 20 to budget)
        J.append(job("BOOST", dict(a, push=1, Omega=b["Omega_b"], C=1, K=1, stream="off", W=0.0, reading="MS",
                                   tend=tend, dtout=(0.25 if pt else 1.0), tf_plunge=b["tf_plunge"],
                                   autostop=(0 if pt else 1), tagx=f"boostN{b['N']}")))
    # ---- C-C2 push off at the physical rate
    for name, tend in (("WB", 6), ("Pal4", 40), ("Draco", 40)):
        a, d = base(name, "canonical")
        J.append(job("CC2", dict(a, push=0, Omega=d["Omega_scaled"], C=1, K=1, stream="off", W=0.0, reading="MS",
                                 tend=tend, dtout=(0.25 if name == "WB" else 1.0), autostop=0, tagx="CC2")))
    # ---- C-C4 mirror Omega -> -Omega
    a, d = base("WB", "canonical")
    J.append(job("CC4", dict(a, push=1, Omega=-d["Omega_scaled"], C=1, K=1, stream="off", W=0.0, reading="MS",
                             tend=6, dtout=0.25, autostop=0, tagx="CC4")))
    b = SYS["boost"]["WB|N6"]
    J.append(job("CC4", dict(a, push=1, Omega=-b["Omega_b"], C=1, K=1, stream="off", W=0.0, reading="MS",
                             tend=12, dtout=0.25, autostop=0, tagx="CC4boostN6")))
    # (the +Omega partners are the PHYS and BOOST runs of WB canonical, compared at equal times)
    # ---- convergence (WB 10 kAU and Pal 4 r_h, canonical, MS, physical rate)
    for name, tend in (("WB", 6), ("Pal4", 40)):
        a, d = base(name, "canonical")
        c = dict(a, push=1, Omega=d["Omega_scaled"], C=1, K=1, stream="off", W=0.0, reading="MS", tend=tend,
                 dtout=(0.25 if name == "WB" else 1.0), autostop=0, tagx="CONV")
        J.append(job("CONV", dict(c, nphi=16)))           # the base partner is the PHYS run (compared at equal times)
        J.append(job("CONV", dict(c, res="lo")))
        if name == "WB":
            J.append(job("CONV", dict(c, rout=4000)))
    # ---- MS with the host's charge streaming (WB canonical)
    a, d = base("WB", "canonical")
    W = d["W_scaled"]
    J.append(job("MSB", dict(a, push=1, Omega=d["Omega_scaled"], C=1, K=1, stream="circ", W=W, reading="MS",
                             tend=1.0, dtout=0.05, dtf_cap=0.5 / W, autostop=0)))
    # ---- core scan (WB canonical, physical rate)
    for rin, tend in ((0.15, 8), (0.1, 6)):
        J.append(job("CORE", dict(a, rin=rin, push=1, Omega=d["Omega_scaled"], C=1, K=1, stream="off", W=0.0,
                                  reading="MS", tend=tend, dtout=0.25, autostop=0, tagx=f"rin{rin:g}")))
    order = ["CC3", "MUT", "PHYS", "CC1n8", "SSB", "CC1", "CC2", "CC4", "MSB", "CONV", "BOOST", "CORE"]
    for j in J:
        if j["group"] == "CC1" and j["args"].get("nphi", 8) != 1:
            j["group"] = "CC1n8"
    return sorted(J, key=lambda j: order.index(j["group"]))


def argv_of(a):
    out = []
    for k, v in a.items():
        if isinstance(v, list):
            out += [f"--{k}"] + [repr(float(x)) for x in v]
        else:
            out += [f"--{k}", repr(float(v)) if isinstance(v, float) else str(v)]
    return out


def tag_of(a, env):
    sys.path.insert(0, HERE)
    import mbf7_run
    p = mbf7_run.parser()
    ns = p.parse_args(argv_of(a))
    t = mbf7_run.tag_of(ns)
    if env.get("MBF7_MUTATE"):
        t += "_MUTATE" + env["MBF7_MUTATE"]
    return t


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--max", type=int, default=4)
    p.add_argument("--only", default="")
    p.add_argument("--list", action="store_true")
    p.add_argument("--skip", default="", help="comma-separated tags not to run")
    p.add_argument("--poll", type=float, default=10.0)
    o = p.parse_args()
    J = jobs()
    if o.only:
        keep = set(o.only.split(","))
        J = [j for j in J if j["group"] in keep]
    for j in J:
        j["tag"] = tag_of(j["args"], j["env"])
    if o.skip:                                  # jobs left out by hand (listed in DEPARTURES.md)
        drop = set(o.skip.split(","))
        J = [j for j in J if j["tag"] not in drop]
    if o.list:
        for j in J:
            print(j["group"], j["tag"])
        print(len(J), "jobs")
        return
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    def alive(pid):
        try:
            os.kill(pid, 0)
            return True
        except OSError:
            return False

    # jobs started by an earlier driver and still running: not started again, counted against --max
    ext = []
    pp = os.path.join(HERE, "logs", "batch_pids.txt")
    if os.path.exists(pp):
        for ln in open(pp):
            w = ln.split()
            if len(w) >= 3 and w[0].isdigit() and alive(int(w[0])):
                ext.append((int(w[0]), w[2]))
    ext_tags = {t for _, t in ext}

    def done(j):
        return os.path.exists(os.path.join(HERE, "runs", j["tag"] + ".json")) or j["tag"] in ext_tags

    queue = [j for j in J if not done(j)]
    running = []
    pidf = open(os.path.join(HERE, "logs", "batch_pids.txt"), "a")
    while queue or running or ext:
        running = [(j, pr) for j, pr in running if pr.poll() is None]
        ext = [(pid, t) for pid, t in ext if alive(pid)]
        mx = o.max
        mf = os.path.join(HERE, "logs", "batch_max.txt")
        if os.path.exists(mf):
            try:
                mx = min(4, int(open(mf).read().strip()))
            except ValueError:
                pass
        while queue and len(running) + len(ext) < mx:
            j = queue.pop(0)
            env = dict(os.environ, OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                       **j["env"])
            log = open(os.path.join(HERE, "logs", j["tag"] + ".log"), "w")
            pr = subprocess.Popen(["nice", "-n", "10", sys.executable, os.path.join(HERE, "mbf7_run.py")]
                                  + argv_of(j["args"]), stdout=log, stderr=subprocess.STDOUT, env=env, cwd=HERE)
            pidf.write(f"{pr.pid} {j['group']} {j['tag']} {time.strftime('%H:%M:%S')}\n")
            pidf.flush()
            running.append((j, pr))
        time.sleep(o.poll)
    pidf.write(f"done {time.strftime('%H:%M:%S')}\n")


if __name__ == "__main__":
    main()
