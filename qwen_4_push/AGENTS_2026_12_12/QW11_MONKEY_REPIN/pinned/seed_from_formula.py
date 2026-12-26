"""Seed a new click-island state from named formulas (pinned click_engine_v3, unmodified).

Usage: python3 seed_from_formula.py SOURCE_RUN NEW_RUN RNG_SEED KEY=FORMULA [KEY=FORMULA ...] [--only=KEY,KEY]

  - SOURCE_RUN: a click_runs_v3/<run> state.pkl to copy (splits, nulls, hall, niche, gen, evals).
  - NEW_RUN:    the state to write (click_runs_v3/<NEW_RUN>/state.pkl).
  - each KEY=FORMULA pair replaces that key's population with 200 mutants (1-4 mutate steps) of
    the given formula (the show() lattice string).
  - --only=KEY,...: prune pops/nulls/hof/niche to the listed keys (default: keep all keys).
Never modifies the source state.  Information only: a seeded island adopts nothing.
"""
import os, sys, pickle, random

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import click_engine_v3 as E
import make_seeded_island as MS

def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    flags = [a for a in sys.argv[1:] if a.startswith("--")]
    src, dst, seed = args[0], args[1], int(args[2])
    keyspec = dict(a.split("=", 1) for a in args[3:])
    only = None
    for fl in flags:
        if fl.startswith("--only="):
            only = [k.strip() for k in fl.split("=", 1)[1].split(",") if k.strip()]
    lab = os.path.join(E.LAB, "click_runs_v3")
    st = pickle.load(open(os.path.join(lab, src, "state.pkl"), "rb"))
    if only:
        for d in ("pops", "nulls", "hof", "niche"):
            if d in st and isinstance(st[d], dict):
                st[d] = {k: v for k, v in st[d].items() if k in only}
    rng = random.Random(seed)
    for key, formula in keyspec.items():
        if key not in st["pops"]:
            raise SystemExit(f"key {key} not in state pops: {sorted(st['pops'])}")
        t = MS.parse_show(formula.strip())
        if E.show(t) != formula.strip():
            raise SystemExit(f"round-trip failed for {formula!r} -> {E.show(t)!r}")
        pop = []
        for _ in range(200):
            x = t
            for _ in range(rng.choice([1, 1, 2, 2, 3, 4])):
                x = E.mutate(rng, x)
            pop.append(x)
        st["pops"][key] = pop
    st["rng"] = rng.getstate()
    os.makedirs(os.path.join(lab, dst), exist_ok=True)
    pickle.dump(st, open(os.path.join(lab, dst, "state.pkl"), "wb"))
    print("wrote", dst, "keys", sorted(st["pops"]), "hof", {k: len(v) for k, v in st["hof"].items()})

if __name__ == "__main__":
    main()
