#!/usr/bin/env python3
"""DR4TIA2 stage 3 blind run (FROZEN_CRITERIA.md section 5): the sets' skies through the registered pipeline's copy. Writes every
sky to work/skies/*.json and, with --collect, all of them into blind_outputs.json; PRINTS ONLY counts, progress and timing, never
a gamma-hat, a median, a kappa or a veto rate.
  caffeinate -i nice -n 17 python3 -I -B tia2g_blind.py --sets PREDC,FIXC [--k0 0 --k1 N]
  caffeinate -i nice -n 17 python3 -I -B tia2g_blind.py --collect
Refuses to run unless stage 2 passed (tia2v_checks.json).
POST HOC, information only. The registered label stays UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, glob, json, time
import tia2g_base as L


def collect():
    allr = {}
    for p in L.POPS:
        files = sorted(glob.glob(os.path.join(L.WORK, "skies", f"sky_{p}_*.json")))
        allr[p] = [json.load(open(f)) for f in files]
    L.jdump(dict(note="DR4TIA2 blind outputs, written unread by tia2g_blind.py --collect. " + L.HDR, skies=allr),
            os.path.join(L.HERE, "blind_outputs.json"))
    print("collected: " + ", ".join(f"{p} {len(v)}" for p, v in allr.items()), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sets", default=""); ap.add_argument("--k0", type=int, default=0); ap.add_argument("--k1", type=int, default=-1)
    ap.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    if a.collect:
        collect(); return
    chk = json.load(open(os.path.join(L.HERE, "tia2v_checks.json")))
    if not chk["word"].startswith("STAGE 2 PASSES"):
        raise SystemExit("stage 2 did not pass: no gamma is formed")
    t0 = time.time()
    sets = [p for p in a.sets.split(",") if p]
    alphas = {L.alpha_of(p) for p in sets}
    assert len(alphas) == 1, "one eccentricity law per process"
    S = L.load_sample(); pool = L.load_pool(alphas.pop()); mods = L.models()
    print(f"[tia2g_blind] sample, pool, models ready ({time.time() - t0:.0f} s)", flush=True)
    for p in sets:
        assert p in L.POPS, p
        k1 = L.NSKY[p] if a.k1 < 0 else min(a.k1, L.NSKY[p])
        for k in range(a.k0, k1):
            if L.stopping():
                print("SIGTERM: stopping cleanly", flush=True); return
            if k % 8 == 0:
                L.V.wait_for_machine(lambda m: print(m, flush=True))
            L.do_sky(p, k, S, pool, mods)
            print(f"  {p} sky {k} written ({time.time() - t0:.0f} s)", flush=True)
    print(f"[tia2g_blind] done ({time.time() - t0:.0f} s, max RSS {L.V.maxrss_gb():.2f} GB). " + L.HDR, flush=True)


if __name__ == "__main__":
    main()
