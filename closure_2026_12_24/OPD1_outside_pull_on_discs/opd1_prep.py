"""OPD1: pulls made before the reading, no speed read: python3 -B -W ignore opd1_prep.py turn 0|1  (30 maps turned about us each) | turnfar 0|1 (the same, softened at 4) | soft 2|4 (other softening) -> _external_data/opd1/"""
from opd1_lib import *; what, k = sys.argv[1], int(sys.argv[2]); Q = sets()
if what == "turnfar": f = lambda R: np.concatenate([np.linalg.norm(pull_fast(q.u @ R.T, q.D, 4.), axis=1) for q in Q]); rng = np.random.default_rng(70 + k); np.savez(PUB1 + f"/turnedfar_{k}.npz", e=np.array([f(turn(rng)) for _ in range(30)]).astype(np.float32)); print("done")
elif what == "soft": np.savez(PUB1 + f"/pull_soft{k}.npz", **{q.tag: pull(q.u, q.D, q.d.cz.values, float(k)) for q in Q}); print("done")
else:
    z = np.load(PUB1 + "/pull.npz"); a = np.concatenate([np.linalg.norm(z[q.tag], axis=1) for q in Q]); f = lambda R: np.concatenate([np.linalg.norm(pull_fast(q.u @ R.T, q.D), axis=1) for q in Q]); t = f(np.eye(3)); say("fast against direct, not turned: logs r %.3f, middle ratio %.3f, spread of the ratio %.3f dex" % (np.corrcoef(np.log10(a), np.log10(t))[0, 1], np.median(t / a), np.log10(t / a).std())); rng = np.random.default_rng(70 + k); np.savez(PUB1 + f"/turned_{k}.npz", e=np.array([f(turn(rng)) for _ in range(30)]).astype(np.float32)); 
    if k == 0: save("opd1_prep.out")
