#!/usr/bin/env python3
"""MBF8 run list and a small queue: at most 4 processes at once, each under nice -n 10.
Usage: python3 runs.py [tag ...]   (no tags: the whole list in priority order; finished tags are skipped)
Writes specs to out/specs/, logs to out/logs/, results to out/<tag>.json, PIDs to out/pids.txt."""
import json, math, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
os.makedirs(os.path.join(OUT, "specs"), exist_ok=True)
os.makedirs(os.path.join(OUT, "logs"), exist_ok=True)

GRID = {
    "WB": {"n_half": 32, "h0": 0.08, "n_u": 8, "L": 20.0},
    "PAL4": {"n_half": 32, "h0": 0.4, "n_u": 12, "L": 200.0},
}
FINE = {
    "WB": {"n_half": 48, "h0": 0.08 * 2 / 3, "n_u": 12, "L": 20.0},
    "PAL4": {"n_half": 48, "h0": 0.4 * 2 / 3, "n_u": 18, "L": 200.0},
}
TEND = {"WB": 6.5, "PAL4": 8.0}
TEND_SSON = {"WB": 1.0, "PAL4": 2.5}
FOOT = {"can": "canonical", "alt": "alt"}


def spec(tag, system, foot, reading, mode, stream="off", grid=None, T=None, core=0.25, **kw):
    s = {"tag": tag, "system": system, "footing": FOOT[foot], "reading": reading, "mode": mode, "stream": stream,
         "grid": grid or GRID[system], "T_end_test": T if T is not None else TEND[system], "steps_per_test": 40,
         "C_omega": 0.8, "tol_rel": 1e-6, "max_wall": 85 * 60}
    if system == "WB":
        s["core"] = core
    s.update(kw)
    return s


def run_list():
    """Priority order (CANDIDATES section 6), with the long convergence runs started early so they end in the budget.
    stop_at_floor: a wide-binary run may stop once only the held core's charge is left (DEPARTURES)."""
    F = {"stop_at_floor": True}
    L = []
    # controls first (cheap) and the mutation twins
    L.append((spec("CC3_WB_can_MS", "WB", "can", "MS", "static"), {}))
    # (the first WB twin, without a step floor, stalled at 0.054 t_est: its dt fell to 1e-6 t_M; it was stopped)
    L.append((spec("CC3m_WB_can_MS", "WB", "can", "MS", "static", T=0.6, dt_floor_test=1.0 / 150), {"MBF8_MUTATE": "1"}))
    L.append((spec("CC3m_PAL4_can_MS", "PAL4", "can", "MS", "static", T=3.0), {"MBF8_MUTATE": "1"}))
    L.append((spec("CC3_PAL4_can_MS", "PAL4", "can", "MS", "static"), {}))
    L.append((spec("CC3_WB_can_SS", "WB", "can", "SS", "static"), {}))
    L.append((spec("P_PAL4_can_MS", "PAL4", "can", "MS", "plunge"), {}))
    # physical circular runs (WB: full 6.5 t_est, at least 5 plunge t_f)
    for foot in ("can", "alt"):
        L.append((spec(f"C_WB_{foot}_MS", "WB", foot, "MS", "circular"), {}))
        L.append((spec(f"C_WB_{foot}_SSoff", "WB", foot, "SS", "circular"), {}))
        L.append((spec(f"C_WB_{foot}_SSon", "WB", foot, "SS", "circular", stream="perp", T=TEND_SSON["WB"]), {}))
    # convergence on the finer grid, started early (long)
    L.append((spec("CV_fine_WB_can_MS", "WB", "can", "MS", "circular", grid=FINE["WB"], T=2.0, **F), {}))
    for foot in ("can", "alt"):
        L.append((spec(f"C_PAL4_{foot}_MS", "PAL4", foot, "MS", "circular"), {}))
        L.append((spec(f"C_PAL4_{foot}_SSoff", "PAL4", foot, "SS", "circular"), {}))
        L.append((spec(f"C_PAL4_{foot}_SSon", "PAL4", foot, "SS", "circular", stream="perp", T=TEND_SSON["PAL4"]), {}))
    L.append((spec("CV_fine_PAL4_can_MS", "PAL4", "can", "MS", "circular", grid=FINE["PAL4"], T=3.0), {}))
    # plunge (C-C1)
    for sysn in ("WB", "PAL4"):
        for foot in ("can", "alt"):
            if not (sysn == "PAL4" and foot == "can"):
                L.append((spec(f"P_{sysn}_{foot}_MS", sysn, foot, "MS", "plunge", **(F if sysn == "WB" else {})), {}))
            L.append((spec(f"P_{sysn}_{foot}_SSon", sysn, foot, "SS", "plunge", stream="along", T=TEND_SSON[sysn]), {}))
            L.append((spec(f"P_{sysn}_{foot}_SSoff", sysn, foot, "SS", "plunge", **(F if sysn == "WB" else {})), {}))
    L.append((spec("C_WB_can_MSstream", "WB", "can", "MS", "circular", stream="ms_linear", T=2.5, **F), {}))
    # box, boost, controls C-C4 and C-C2, core, time step
    L.append((spec("CV_box2_WB_can_MS", "WB", "can", "MS", "circular",
                   grid={"n_half": 40, "h0": 0.08, "n_u": 8, "L": 40.0}, T=2.0, **F), {}))
    L.append(("BOOST", {}))
    L.append((spec("CC4_WB_can_MS_mirror", "WB", "can", "MS", "circular", omega_sign=-1, T=2.5, **F), {}))
    L.append((spec("CC2_WB_can_MS", "WB", "can", "MS", "pushoff"), {}))
    L.append((spec("CORE015_fine_WB_can_MS", "WB", "can", "MS", "circular", grid=FINE["WB"], core=0.15, T=2.0, **F), {}))
    # time-step check: CANDIDATES froze 0.5/omega_p; the runs use 0.8/omega_p (DEPARTURES item)
    L.append((spec("DT05_WB_can_MS", "WB", "can", "MS", "circular", C_omega=0.5, T=2.5, **F), {}))
    return L


def boost_specs():
    r = json.load(open(os.path.join(OUT, "P_PAL4_can_MS.json")))
    tf = r["t_f"][0]
    test = r["inputs"]["t_est"]
    Pb = 6 * tf
    Ob = 2 * math.pi / Pb
    b = spec("B6_PAL4_can_MS", "PAL4", "can", "MS", "boost", Omega_b=Ob, T=3 * Pb / test, steps_per_test=20,
             P_b=Pb, t_f_plunge=tf)
    m = spec("B6_PAL4_can_MS_mirror", "PAL4", "can", "MS", "boost", Omega_b=Ob, T=1 * Pb / test, steps_per_test=20,
             P_b=Pb, t_f_plunge=tf, omega_sign=-1)
    return [(b, {}), (m, {})]


def done(tag, env):
    # finished (its JSON exists) or still running from an earlier runner (a live mbf8.py on its spec file)
    t = tag + ("_MUTATE" if env.get("MBF8_MUTATE") == "1" else "")
    if os.path.exists(os.path.join(OUT, t + ".json")):
        return True
    pf = os.path.join(OUT, "pids.txt")
    if os.path.exists(pf):
        for line in open(pf):
            pid, name = line.split()[:2]
            if name == t:
                st = subprocess.run(["ps", "-p", pid, "-o", "command="], capture_output=True, text=True).stdout
                if "mbf8.py" in st and (t + ".json") in st:
                    return True
    return False


def main():
    want = set(sys.argv[1:])
    queue = run_list()
    running = []
    pidf = open(os.path.join(OUT, "pids.txt"), "a")

    def alive_others():
        # live mbf8.py processes started earlier (listed in out/pids.txt) that this runner did not start
        n = 0
        mine = {p.pid for p, _ in running}
        for line in open(os.path.join(OUT, "pids.txt")):
            pid = int(line.split()[0])
            if pid in mine:
                continue
            st = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True).stdout
            if "mbf8.py" in st:
                n += 1
        return n

    while queue or running:
        running = [(p, t) for (p, t) in running if p.poll() is None]
        while queue and len(running) + alive_others() < 4:
            s, env = queue.pop(0)
            if s == "BOOST":
                if not os.path.exists(os.path.join(OUT, "P_PAL4_can_MS.json")):
                    if any(t == "P_PAL4_can_MS" for _, t in running):
                        queue.append(("BOOST", {}))
                        break
                    continue
                queue = boost_specs() + queue
                continue
            if want and s["tag"] not in want:
                continue
            if done(s["tag"], env):
                continue
            tag = s["tag"] + ("_MUTATE" if env.get("MBF8_MUTATE") == "1" else "")
            sf = os.path.join(OUT, "specs", tag + ".json")
            json.dump(s, open(sf, "w"), indent=1)
            e = dict(os.environ)
            e.update(env)
            log = open(os.path.join(OUT, "logs", tag + ".log"), "w")
            p = subprocess.Popen(["nice", "-n", "10", sys.executable, "-W", "ignore", os.path.join(HERE, "mbf8.py"), sf],
                                 stdout=log, stderr=subprocess.STDOUT, env=e, cwd=HERE)
            pidf.write(f"{p.pid} {tag} {time.strftime('%H:%M:%S')}\n")
            pidf.flush()
            running.append((p, s["tag"]))
            print(time.strftime("%H:%M:%S"), "started", tag, p.pid, flush=True)
        time.sleep(10)
    print(time.strftime("%H:%M:%S"), "queue empty", flush=True)


if __name__ == "__main__":
    main()
