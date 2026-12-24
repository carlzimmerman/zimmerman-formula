"""HOP1 part B, all sets in one queue, so that no slow satellite holds up the rest: control in empty space, the vote, what is beside, the rows. Same functions, same files as hop1_sat.py, hop1_empty.py, hop1_beside.py; leaves out what is there. python3 -B hop1_queue.py PROCS [set,set]. Information only; adopts nothing"""
from hop1_sat import *; import hop1_empty as em
SETS = "main empty1 empty2 keep loosewind0 loosewind1 f_Mb8 g_half h_light i_K333 main2000".split()
def do(j):
    s, foot, z = j; import hop1_beside as be; t = time.time()
    if s in ROWS: one((z, foot, s)); return s, foot, z["name"], time.time() - t
    r = em.empty((z, foot, int(s[5:]), 500.)) if s.startswith("empty") else be.two((z, foot, int(s[9:])))
    with open(E + "/sat_%s_%s.jsonl" % (foot, s), "a") as f: f.write(r + "\n")
    return s, foot, z["name"], time.time() - t
if __name__ == "__main__":
    S = sys.argv[2].split(",") if len(sys.argv) > 2 else SETS; J = []; Z = o.satellites()
    for s in S:
        for foot in ("canonical", "alt"):
            F = E + "/sat_%s_%s.jsonl" % (foot, s); done = {json.loads(l)["name"] for l in open(F)} if os.path.exists(F) else set(); J += [(s, foot, z) for z in Z if z["name"] not in done]
    with Pool(int(sys.argv[1])) as p:
        for r in p.imap_unordered(do, J): print("%s %s %s %.0f s" % r, flush=True)
