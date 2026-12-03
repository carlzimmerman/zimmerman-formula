"""DR4EA1 phase B fetch (S8 / S4 again): the phase A fetch code (ea1a_fetch.py, imported unchanged) pointed at phase B's
own data directory, manifest, transfer ledger, FETCH_STATE and STOP_REQUEST, with phase B's queues.

Owner decision 2026-12-03h, GO DR4EA1 PHASE B: DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA) for the 26,222 DR4CS1 R
components (queue B1, sorted by source_id) and the 20,000 shell field stars (queue B3, the default_rng(20261208)
permutation order); anonymous only (a login request stops it); at most 2 connections; transfer cap 60 GB (phase B's own
ledger); stop below 150 GB free disk; STOP_REQUEST in the phase B data directory stops it at a batch boundary. Missing ids
are re-requested once (queue R), as phase A. Every rule of the transport is ea1a_fetch's; nothing here changes phase A's
module on disk or phase A's running process (this is a separate process with its own module globals).

Started only by ea1b_start_after_A.sh, after phase A's FETCH_STATE reads DONE (or "STOPPED: transfer cap"), so phase A and
phase B never use DataLink at the same time (2 connections in all).

    python3 -B ea1b_fetch.py run [--batch 25] [--conn 2]
    python3 -B ea1b_fetch.py status
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import argparse, os, threading
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ea1a_fetch as F                                                            # noqa: E402  (the phase A code, unchanged)

PHB = Path(os.environ.get("EA1B_DATA", str(F.DATA / "phaseB")))                   # override: dry run / code tests only
STATUS_B = HERE / ("fetch_status_phaseB.txt" if "EA1B_DATA" not in os.environ else "fetch_status_phaseB_TEST.txt")
_ORIG_WRITE_STATUS = F.write_status
_WS_LOCK = threading.Lock()


def queues_b():
    B = np.load(PHB / "samples_phaseB.npz")
    return [("B1", B["cat"]), ("B3", B["field_order"])]


def write_status_b(*a, **k):
    with _WS_LOCK:
        _ORIG_WRITE_STATUS(*a, **k)
        try:
            txt = F.STATUS.read_text().replace("DR4EA1 phase A fetch status", "DR4EA1 phase B fetch status", 1)
            tmp = F.STATUS.with_suffix(".tmpb"); tmp.write_text(txt); os.replace(tmp, F.STATUS)
        except OSError:
            pass


def point_at_phase_b():
    F.DATA = PHB
    F.RAW = PHB / "raw"
    F.MAN = PHB / "manifest.jsonl"
    F.LEDGER = PHB / "transfer_ledger.json"
    F.STATUS = STATUS_B
    F.queues = queues_b
    F.write_status = write_status_b
    assert F.CAP_BYTES == 60e9 and F.MIN_FREE == 150e9 and F.MAX_IDS == 50


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("run", "status"))
    ap.add_argument("--batch", type=int, default=25)
    ap.add_argument("--conn", type=int, default=2)
    a = ap.parse_args()
    point_at_phase_b()
    if a.cmd == "run":
        PHB.mkdir(parents=True, exist_ok=True)
        (PHB / "FETCH_STATE").write_text("RUNNING\n")
        F.run(a.batch, a.conn)
    else:
        print(F.STATUS.read_text() if F.STATUS.exists() else "no status")
    return 0


if __name__ == "__main__":
    sys.exit(main())
