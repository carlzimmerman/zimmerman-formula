"""HOP1, beside, no vote: part B once more when a satellite's charge meets only the host's LOOSE charge (OBY1's rule 3; its table of loose charge and its path, imported read-only), with the purse and going over of this page.
python3 -B hop1_beside.py <foot,foot> <procs>. keep 0: the page's rule 4; keep 1: inside its own push none goes over. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED"""
import sys, os, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../OBY1_each_halo_is_one_body")
from hop1_sat import *; import oby1_hold as y1
def two(j):
    z, foot, keep = j; H = o.Host(foot); A = y1.loose(foot); rho = lambda r, age: y1.dens(A, r, age); H.rho = np.mean([rho(H.r, q) for q in np.arange(0, 6.01, .25)], 0); q = y1.path(z, H, rho)
    if q is None: return json.dumps(dict(name=z["name"], broken=False, kind="not touched"))
    tab, m, T, kind, near = q; hh = np.linalg.norm(tab[:, 8:11], axis=1); n = tab[:, 8:11] / np.maximum(hh, 1e-9)[:, None]; r = np.interp(-hh, -H.gc[(H.r > 10) & (H.gc > 0)], H.r[(H.r > 10) & (H.gc > 0)]); r = np.where(hh > 0, r, H.edge)
    y = np.concatenate([np.cumsum((.5 * (H.gc[1:] + H.gc[:-1]) * np.diff(H.r))[::-1])[::-1], [0]]); t = np.c_[tab, np.interp(r, H.r, y)]
    d = body(z["Ms"], z["Rh"], z["sig"], t, foot, N=2000, keep=float(keep), uh=1.1 * np.sqrt(G * 6.6e10 * A0[foot])); d.update(name=z["name"], met=m, gyr=T, broken=bool(b.broken(d, z["sig"]))); return json.dumps({k: float("%.5g" % v) if isinstance(v, float) else v for k, v in d.items()})
if __name__ == "__main__":
    for foot in sys.argv[1].split(","):
        for keep in (0, 1):
            F = E + "/sat_%s_loosewind%d.jsonl" % (foot, keep); done = {json.loads(l)["name"] for l in open(F)} if os.path.exists(F) else set()
            with Pool(int(sys.argv[2])) as p, open(F, "a") as f:
                for s in p.imap_unordered(two, [(z, foot, keep) for z in o.satellites() if z["name"] not in done]): f.write(s + "\n"); f.flush()
