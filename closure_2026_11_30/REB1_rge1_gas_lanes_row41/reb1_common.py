#!/usr/bin/env python3
"""REB1 common pieces (CRITERIA.md, commit de2b605e3e): RGE1's layout library imported read-only, the table cache
(rebuilt here, not committed), membership sets (RGE1's EUC20 file, or this lane's P / F / S from reb1_membership.json).
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RGE1 = os.path.join(REPO, "closure_2026_11_29", "RGE1_euclid_lens_rows_adopted_rule")
sys.path.insert(0, RGE1)
import rge1_layout as RL                                             # noqa: E402
FOOTS = RL.FOOTS
CACHE = os.path.join(HERE, "reb1_tables.npz")                         # not committed
MEMB_JSON = os.path.join(HERE, "reb1_membership.json")
DATA = os.path.join(REPO, "_external_data", "euclid_dr1_eclipse")
MUT = "--mutate" in sys.argv
TWIN = -1.0 if MUT else 1.0          # AMENDMENTS.md A1: D flipped once on every path (tables built with SIGN -1, SIGN then reset)
def rel(p): return os.path.relpath(p, REPO)
def tables():
    cache = CACHE if not MUT else CACHE.replace(".npz", "_MUTATE.npz")
    RL.SIGN[0] = TWIN
    try: return RL.tables(log=lambda s: print(s, file=sys.stderr, flush=True), cache=cache)
    finally: RL.SIGN[0] = 1.0
def membership(which="EUC20"):
    """EUC20: RGE1's sets. P, F, S: this lane's Euclid-lens sets re-solved with the boost."""
    if which == "EUC20": return RL.membership()
    M = json.load(open(MEMB_JSON if not MUT else MEMB_JSON.replace(".json", "_MUTATE.json")))
    return {ft: set(M["sets"][which][ft]) for ft in FOOTS}
if __name__ == "__main__" and "--tables" in sys.argv:
    tables(); print("tables ready")
