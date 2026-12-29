"""After the key was opened: skies made by the FIRST program, to be read by the second. 60 a kind; hidden stars 1 in 7 or 1 in 3."""
import sys; sys.path.insert(0, '../WPD2_hidden_stars_left_free')
from wpd2 import *
z = np.load(REPO / "_external_data/wpd2b/lists.npz"); o = np.argsort(D["s"]); r = np.argsort(z["s"]); out = {}
def one(law, sh, shape, rng):
    todo = np.arange(N); O = np.empty((N, 2))
    while len(todo):
        k = len(todo); h = rng.random(k) < sh; m = np.where(h, rng.uniform(1.05, 1.6, k), 1.); kick = np.where(h, np.exp(rng.uniform(np.log(.2), np.log(3), k)), 0.); v, ok = motions(law, todo, m, shape, kick, rng); ok &= cells(v, todo) >= 0; O[todo[ok]] = v[ok]; todo = todo[~ok]
    q = np.empty((N, 2), np.float32); q[r] = O[o]; return q
for law, sh, x in (("can", .14, .4), ("can", .14, 1.), ("can", .33, .4), ("can", 0., .4), ("alt", .14, .4), ("alt", .14, 1.), ("alt", .33, .4), ("newton", .14, .4)):
    rng = np.random.default_rng([4242, int(100 * sh), int(10 * x), len(law) + ord(law[0])]); out["%s_%d_%.1f" % (law, 100 * sh, x)] = np.array([one(law, sh, x, rng) for _ in range(60)])
np.savez(OUT2 / "cross.npz", **out); print(list(out))
