"""LHL1, no vote: the scores with less noise. Every draw of lhl1_pairs.py sees each pair from 6 random directions; here from 30. Nothing else changes (its functions are imported, the simulated sky's files are the same).
  NPROC=10 python3 -W ignore -B lhl1_many.py move    -> _external_data/lhl1/many
  python3 -W ignore -B lhl1_many.py score            -> lhl1_many.out, .json   (the rows' t are read from lhl1_score.json)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; A_ = sys.argv[1:]; sys.argv = ["x"]; import lhl1_pairs as L; from lhl1_pairs import *; import glob; A = A_
L.SM = LS + "/many"; os.makedirs(L.SM + "/mv", exist_ok=True); _p = L.project
def project30(T, w, seed): return _p(T, w, seed, nd=30)
L.project = project30
def mv(j): L.move(j)
if __name__ == "__main__":
    if A[0] == "move":
        t0 = time.time()
        for f in glob.glob(LS + "/sky_*.json"):
            q = L.SM + "/" + os.path.basename(f)
            if not os.path.exists(q): os.symlink(f, q)
        with ProcessPoolExecutor(int(os.environ.get("NPROC", 4))) as ex: list(ex.map(mv, JM))
        print(f"many directions, moves done, {time.time() - t0:.0f} s"); sys.exit()
    W = json.load(open(HERE + "/lhl1_score.json")); K0 = {"canonical": 5.87, "alt": 6.07}; w1 = lambda x: "OPEN AGAIN" if x < 3 else "ONLY STRAINED" if x < 5 else "STAYS SHUT"; rows = [k.split("|")[1] for k in W if k.startswith("canonical|") and k != "canonical|word"]; SC = {n: score(W[f"canonical|{n}"]["q"], W[f"canonical|{n}"]["t"]) for n in rows}; out = {}
    P("30 directions a draw in place of 6; W1 (light and pairs, soft clock), W2 (2 per Mpc), W1 with clusters, threshold clock at 0.08 and 0.13; in brackets the frozen count")
    for f in FT:
        b0 = one(SC[rows[0]], f, 2.)
        for n in rows: r, o = SC[n], W[f"{f}|{n}"]; a, m = least(r, f, "kwh", "T"); c = K0[f] + one(r, f, 2.) - b0; j = least(r, f, "kwh", "J")[0]; y = [r["o"][f, ("own", v)]["T"] for v in (.08, .13)]; out[f"{f}|{n}"] = dict(W1=a, mu=m, W2=c, clusters=j, own08=y[0], own13=y[1], per_mu={f"{x:g}": r["o"][f, ("kwh", x)]["T"] for x in (3.5, 5., 6.3, 8., 10.)}); P(f"   {f:9s} {n:38s} {a:.2f} ({o['W1']:.2f}) {w1(a)} at {m:g}, {c:.2f} ({o['W2']:.2f}), {j:.2f} ({o['clusters']:.2f}), {y[0]:.2f} ({o['own08']:.2f}) {y[1]:.2f} ({o['own13']:.2f})")
    json.dump(out, open(HERE + "/lhl1_many.json", "w"), indent=0); P("LHL1, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/lhl1_many.out", "w").write("\n".join(LG) + "\n")
