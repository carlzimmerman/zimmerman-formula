"""LATE step 1a: MGP1's two-body replay with the push switched on t Gyr before the pair is seen. python3 -B late_replay.py <canonical|alt> <main|held 3|back first> -> replay_<foot>_<row>.npy [mu][t][draw 13][ring]"""
from late_common import *
TG = (.3, .6, 1.2, 2.1, 2.9, 3.8)
if __name__ == "__main__":
    f, row = sys.argv[1:3]; T = ML.truepairs(); T = ML.run(T, T8, dt=.004, back=True) if row == "back first" else T; kw = dict(held=3.) if row == "held 3" else {}
    w = lambda q: [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0] for k in range(13)]; out = np.zeros((4, len(TG) + 1, 13, 4)); t = 0.; q = T; st = {}
    for x in (3.8, 2.9, 2.1, 1.2, .6, .3): dt = T8 - x - t; q = ML.run(q, dt, dt=.004) if dt > 1e-9 else q; t = T8 - x; st[x] = q
    q0 = ML.run(q, .3, dt=.004); out[:, 0] = w(q0)
    for i, m in enumerate(MUS(f)):
        for j, x in enumerate(TG): out[i, j + 1] = w(ML.run(st[x], x, mu=m, foot=f, dt=.004, **kw))
        print(f, row, m, np.round(out[i, 1:].mean(1) / out[i, 0].mean(0), 3).tolist(), flush=True)
    np.save(f"{HERE}/replay_{f}_{row.replace(' ', '_')}.npy", out)
