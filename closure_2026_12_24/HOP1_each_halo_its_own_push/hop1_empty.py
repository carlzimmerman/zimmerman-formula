"""HOP1, control: all 26 satellites with nothing around them (no charge of the host, no push, no pull), their own charge meeting itself, for the time each has been inside. None may break. python3 -B hop1_empty.py <foot,foot> <procs> [seed]. Information only; adopts nothing"""
from hop1_sat import *
def empty(j):
    z, foot, seed, K = j; H = o.Host(foot); t = latest(z, H, 75., 500.)
    if t is None: return json.dumps(dict(name=z["name"], broken=False, kind="not touched"))
    q = t[0].copy(); q[:, 1] = 0; q[:, 5:] = 0; r = body(z["Ms"], z["Rh"], z["sig"], q, foot, N=2000, seed=seed, K=K); r.update(name=z["name"], gyr=t[2], broken=bool(b.broken(r, z["sig"]))); return json.dumps({k: float("%.5g" % v) if isinstance(v, float) else v for k, v in r.items()})
if __name__ == "__main__":
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    for foot in sys.argv[1].split(","):
        F = E + "/sat_%s_empty%d.jsonl" % (foot, seed); done = {json.loads(l)["name"] for l in open(F)} if os.path.exists(F) else set()
        with Pool(int(sys.argv[2])) as p, open(F, "a") as f:
            for s in p.imap_unordered(empty, [(z, foot, seed, 500.) for z in o.satellites() if z["name"] not in done]): f.write(s + "\n"); f.flush()
