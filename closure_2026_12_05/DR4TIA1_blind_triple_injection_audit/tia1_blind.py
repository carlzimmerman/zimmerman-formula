#!/usr/bin/env python3
"""DR4TIA1 blind run (criteria section 5): the injected populations' skies through the registered pipeline's copy. Writes every
sky to work/skies/*.json and, with --collect, all of them into blind_outputs.json; PRINTS ONLY counts, progress and timing,
never a gamma-hat, a median or a veto rate.
  caffeinate -i nice -n 17 python3 -I -B tia1_blind.py --pops PDR4,PC [--k0 0 --k1 N]
  caffeinate -i nice -n 17 python3 -I -B tia1_blind.py --collect
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, glob, json, time
import tia1_lib as L

BLIND_POPS = ("PDR4", "PC", "PHI", "PLO", "T2", "TV", "TBc", "TBa")


def collect():
    allr = {}
    for p in BLIND_POPS:
        files = sorted(glob.glob(os.path.join(L.WORK, "skies", f"sky_{p}_*.json")))
        allr[p] = [json.load(open(f)) for f in files]
    L.jdump(dict(note="DR4TIA1 blind outputs, written unread by tia1_blind.py --collect. " + L.HDR, skies=allr),
            os.path.join(L.HERE, "blind_outputs.json"))
    print("collected: " + ", ".join(f"{p} {len(v)}" for p, v in allr.items()), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pops", default=""); ap.add_argument("--k0", type=int, default=0); ap.add_argument("--k1", type=int, default=-1)
    ap.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    if a.collect:
        collect(); return
    t0 = time.time()
    sf = json.load(open(os.path.join(L.HERE, "tia1_calib.json")))["sf_dr4"]
    S = L.load_sample(); pool = L.load_pool(); mods = L.models()
    pops = [p for p in a.pops.split(",") if p]
    for p in pops:
        assert p in BLIND_POPS, p
        k1 = L.NSKY[p] if a.k1 < 0 else min(a.k1, L.NSKY[p])
        for k in range(a.k0, k1):
            if L.stopping():
                print("SIGTERM: stopping cleanly", flush=True); return
            if k % 8 == 0 and L.disk_free_gb() < 154:
                print("disk below 154 GB: pausing (stopped)", flush=True); return
            L.do_sky(p, k, S, pool, mods, sf)
            print(f"  {p} sky {k} written ({time.time() - t0:.0f} s)", flush=True)
    print(f"[tia1_blind] done ({time.time() - t0:.0f} s). " + L.HDR, flush=True)


if __name__ == "__main__":
    main()
