#!/usr/bin/env python3
"""DR4CS1 fetch-and-build lane: builder stage E (30 shifted chance-alignment realisations), one file per realisation.

A patched copy of the frozen builder's `_e` (build_catalog.py lines 567-581; BUILD_PLAN 1.3): the same calls
(`BC.pair_search(S, keep, shift=True, seed=r + 1)`, `BC.orient(..., dedup=False)`) and the SAME sequential
`rng = default_rng(BC.SEED)` mask draws, but each realisation is saved to its own file and freed, so the shell's
realisations never sit in memory together. Resumable: each realisation file carries the generator state after its
draw; a restart continues from the last complete file. Preemptible: SIGTERM stops at once (the realisation being
built is lost, the files written stay). CHANCE_MODE is the builder's default ("elbadry").

  python3 -B .../cs1fb_stage_e.py --ext <folder with stage_A.npz, stage_B.npz> --out <folder> --nproc 4
          [--compare <a stage_E.npz to compare array for array>]        (gate E-stageE on the 12-02 extract)

Prints counts only. Builder unedited. kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, os, signal, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "catalog_builder"))
import build_catalog as BC  # noqa: E402
import socket  # noqa: E402


def _blocked(*a, **k):
    raise RuntimeError("network disabled")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = _blocked


_MAIN_PID = os.getpid()


def _term(signum, frame):
    if os.getpid() != _MAIN_PID:          # a pool worker being terminated by its pool: exit quietly
        os._exit(0)
    raise SystemExit(f"SIGTERM: stopped; completed realisation files stay (resumable)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ext", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--compare", default=None)
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, _term)
    assert BC.CHANCE_MODE == "elbadry" and BC.N_SHIFT == 30
    BC.NPROC = a.nproc
    ext, out = Path(a.ext), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    P = lambda s: print(f"[{time.time() - t0:7.0f} s] {s}", flush=True)
    S = dict(np.load(ext / "stage_A.npz"))
    Bn = np.load(ext / "stage_B.npz")["n_nbr"]
    keep = np.flatnonzero(Bn <= 30)
    P(f"stage A {len(S['ra']):,} sources; {len(keep):,} with <= 30 neighbours; nproc {a.nproc}")
    ref = np.load(a.compare) if a.compare else None
    rng = np.random.default_rng(BC.SEED)
    gate = []
    for r in range(BC.N_SHIFT):
        f = out / f"stage_E_r{r:02d}.npz"
        meta = out / f"stage_E_r{r:02d}.json"
        if f.exists() and meta.exists():
            m = json.loads(meta.read_text())
            if m.get("sha256") == hashlib.sha256(f.read_bytes()).hexdigest():
                st = m["rng_state_after"]
                st["state"]["state"], st["state"]["inc"] = int(st["state"]["state"]), int(st["state"]["inc"])
                rng.bit_generator.state = st
                P(f"realisation {r}: kept from an earlier run ({m['n_chance_pairs']:,} chance pairs)")
                if ref is not None:
                    z = np.load(f)
                    gate.append(dict(r=r, equal=all(np.array_equal(z[k], ref[f"{k}{r}"]) for k in ("a", "b", "th"))))
                continue
        t1 = time.time()
        p1, p2, th = BC.orient(S, *BC.pair_search(S, keep, shift=True, seed=r + 1), dedup=False)
        m = rng.random(len(p1)) < 0.5                     # N(N+1) -> N(N+1)/2, the builder's sequential draws
        p1, p2, th = p1[m], p2[m], th[m]
        tmp = out / f"stage_E_r{r:02d}.tmp.npz"
        np.savez(tmp, a=p1, b=p2, th=th)
        os.replace(tmp, f)
        st = rng.bit_generator.state
        st = dict(st, state={"state": str(st["state"]["state"]), "inc": str(st["state"]["inc"])})
        meta.write_text(json.dumps(dict(r=r, n_chance_pairs=int(m.sum()), sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
                                        seconds=round(time.time() - t1, 1), rng_state_after=st), indent=1) + "\n")
        P(f"realisation {r}: {m.sum():,d} chance pairs ({time.time() - t1:.0f} s)")
        if ref is not None:
            eq = all(np.array_equal(x, ref[f"{k}{r}"]) for k, x in (("a", p1), ("b", p2), ("th", th)))
            gate.append(dict(r=r, equal=bool(eq)))
            P(f"  gate: realisation {r} array-for-array equal to the reference: {eq}")
        del p1, p2, th, m
    rec = dict(n_realisations=BC.N_SHIFT, n_chance_pairs_total=sum(json.loads((out / f"stage_E_r{r:02d}.json").read_text())["n_chance_pairs"]
                                                                    for r in range(BC.N_SHIFT)),
               seconds=round(time.time() - t0, 1), nproc=a.nproc)
    if ref is not None:
        rec.update(compare=a.compare, compare_sha256=hashlib.sha256(Path(a.compare).read_bytes()).hexdigest(),
                   realisations_equal=sum(g["equal"] for g in gate), realisations_compared=len(gate),
                   word="STAGE E PER REALISATION IDENTICAL" if len(gate) == 30 and all(g["equal"] for g in gate) else "STAGE E DIFFERS")
    (out / "stage_E_summary.json").write_text(json.dumps(rec, indent=1) + "\n")
    P(json.dumps(rec))
    return 0 if ref is None or rec["word"].endswith("IDENTICAL") else 2


if __name__ == "__main__":
    sys.exit(main())
