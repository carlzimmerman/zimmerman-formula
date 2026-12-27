"""GFL2C runs: GFL2B's own program called from outside. go2c.py ROW FOOT      ROW: C1 C2 B A D (FROZEN_CRITERIA.md). go2c.py queue: all rows, three at once; finished ones are skipped, cut ones go on from their last stored step."""
import os, shutil, subprocess, sys, time
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, '..', '..'); B2 = os.path.join(REPO, 'closure_2026_12_24', 'GFL2B_blind_galaxy_from_lumps'); EX = os.path.join(REPO, '_external_data', 'gfl2c'); OLD = os.path.join(REPO, '_external_data', 'gfl2b')
#        seed  kind     draw  EARLY (None: as committed)  until
ROWS = dict(C1=(0, 'soft3', 1, None, None), C2=(0, 'soft3', 1, 0., None), B=(1008, 'soft3', 2, None, 3.), A=(1008, 'soft3', 1, 0., None), D=(1008, 'main', 1, 0., None))
out = lambda row, foot: os.path.join(EX, row, '%d_%s_%s_%d.npz' % (ROWS[row][0], ROWS[row][1], foot, ROWS[row][2]))
def one(row, foot):
    seed, kind, draw, early, until = ROWS[row]; d = os.path.join(EX, row); os.makedirs(d, exist_ok=True)
    if seed: [shutil.copy(os.path.join(OLD, f), d) for f in ('fine_%d.npz' % seed, 'coarse_%d.npz' % seed) if not os.path.exists(os.path.join(d, f))]
    sys.path.insert(0, B2); import lib, run
    run.EXT = d                                                                  # where this lane's runs go
    if early is not None: lib.EARLY = early
    if until:
        def short(S, name, ck=None, every=25):                                   # run.go, cut at `until`; same stops, so the same steps
            O = dict(book=[]); T0 = time.time(); used = 0.; st = [run.T1, run.age(2.)]
            if ck and os.path.exists(ck): st, O, _, used = S.load(ck); print(name, 'goes on at t %.2f' % S.t, flush=True)
            while S.t < until:
                q = st[0]
                while S.t < q - 1e-9 and S.t < until:
                    S.step(q); S.t = q if abs(S.t - q) < 1e-9 else S.t; O['book'].append([S.t] + [S.book.get(k, 0) for k in ('net_standin', 'net_cube', 'add', 'n', 'rounds', 'err', 'even')])
                    if ck and S.n % every == 0: S.save(ck, (st, O, {}, used + time.time() - T0)); print(f'{name} n {S.n} t {S.t:.2f} {used + time.time() - T0:.0f} s, free {1 - S.calm.mean():.4f} breakings {S.led[1]:.0f}', flush=True)
                if S.t >= q - 1e-9:
                    if S.xb is None: S.startball()
                    st = st[1:]
            print(f'{name} DONE {used + time.time() - T0:.0f} s, {S.n} common steps', flush=True); return dict(book=run.np.array(O['book']), t=run.np.array([S.t]))
        run.go = short
    print(row, foot, 'EARLY', lib.EARLY, 'softening', 3. if kind == 'soft3' else 1.5, flush=True); run.main(seed, kind, foot, draw)
if __name__ == '__main__':
    a = sys.argv
    if a[1] != 'queue': one(a[1], a[2]); sys.exit()
    os.makedirs(EX, exist_ok=True); L = [(r, f) for r in ('C2', 'B', 'A', 'C1', 'D') for f in ('canonical', 'alt')]; run_ = []; env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
    while L or run_:
        run_ = [p for p in run_ if p.poll() is None]
        if L and len(run_) < 3:
            r, f = L.pop(0)
            if not os.path.exists(out(r, f)): run_.append(subprocess.Popen(['nice', '-n', '10', sys.executable, '-B', os.path.abspath(__file__), r, f], env=env, stdout=open(os.path.join(EX, f'log_{r}_{f}.txt'), 'a'), stderr=subprocess.STDOUT)); time.sleep(5)
            continue
        time.sleep(20)
