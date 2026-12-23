"""KWH2B: light tables of the soft clock's halos at settings KWH1B had not made, by KWH1B's own solver (imported, unchanged), written to _external_data/kwh2b.
python3 -W ignore -B kwh2b_tables.py WORKER NWORKERS ; restartable, one file per part of six masses. Reads no light.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time, random
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); BIG = os.path.join(os.path.dirname(UP), "_external_data", "kwh2b")
sys.path.insert(0, os.path.join(UP, "KWH1B_blind_whole_halo")); sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock"))
import numpy as np, kwh1b_halos as H
H.EXT = BIG                                   # its outside tables are copied there; nothing is written into KWH1B's folder
STEP = 6
# KWH1B's solver reads the constant C of an asked share off a curve and stops if that very C has no halo (at a border between two kinds of halo). Here the nearest C that has one is taken (DEPARTURES 5); steps of C printed
_sh, _br, _cu = H.shoot, H.branches, H.curve; _on = [False]; NUDGE = []
def _curve(*a, **k): _on[0] = False; return _cu(*a, **k)
def _branches(*a, **k): r = _br(*a, **k); _on[0] = True; return r
def _shoot(m, C, full=False, frac=1.):
    r = _sh(m, C, full, frac)
    if _on[0] and np.ndim(C) == 0 and r[2][0] == 0:
        for d in np.geomspace(1e-7, 3e-2, 40):
            for s in (-1, 1):
                r = _sh(m, C * (1 + s * d), full, frac)
                if r[2][0] > 0: NUDGE.append(s * d); return r
    return r
H.shoot, H.branches, H.curve = _shoot, _branches, _curve
JOBS = [(th, mu) for th, mu in ((.5, 7.), (.8, 7.), (.5, 8.), (.8, 8.), (.5, 10.), (.8, 3.5), (.8, 5.), (.95, 6.3), (.95, 8.), (.95, 5.), (.95, 10.), (.95, 3.5), (.95, 7.))]
def name(th, ft, mu, k): return os.path.join(BIG, f"light_{th:g}_{ft}_{mu:g}_{k:03d}.npz")
if __name__ == "__main__":
    import clf5_fit as F5; w, n = int(sys.argv[1]), int(sys.argv[2]); parts = [(th, mu, ft, k) for th, mu in JOBS for ft in H.FT for k in range(0, len(F5.LB), STEP)]
    for i, (th, mu, ft, k) in enumerate(parts):
        p = name(th, ft, mu, k); lock = p + ".lock"
        if os.path.exists(p): continue
        try: os.close(os.open(lock, os.O_CREAT | os.O_EXCL))
        except FileExistsError: continue
        t = time.time(); NUDGE.clear(); H.use(th); O, Q, I = [], [], []
        for l in F5.LB[k:k + STEP]:
            o, q, inf = H.light(10 ** l, ft, mu, H.XK, F5.ED); O.append(o); Q.append(q); I.append([inf[v] for v in ("Xb", "xs", "several", "down", "miss", "Xmax", "off")])
        np.savez(p + f".{os.getpid()}.npz", o=np.array(O), q=np.array(Q), inf=np.array(I)); os.replace(p + f".{os.getpid()}.npz", p); os.remove(lock); print(th, ft, mu, k, f"{time.time() - t:.0f} s", "largest step of C %.1e, %d steps" % (max(map(abs, NUDGE), default=0), len(NUDGE)), time.strftime("%H:%M:%S"), flush=True)
