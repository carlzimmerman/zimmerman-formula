"""OPR11 blind, after the count: why a push that never ends scores more here than CLF5's 6.00 / 6.36. My score formula and rows on WGH1's own stored widths (push without end, stiffness 0) and on mine; also with the two rows CLF5 lets vote and this lane's brief does not."""
import b_pairs as B; from b_pairs import *
L = []
def P(s): print(s); L.append(s)
if __name__ == "__main__":
    c = json.load(open(os.path.join(os.path.dirname(os.path.dirname(HERE)), "CLF5_lone_galaxies_weigh_the_clock", "clf5_pairs.json")))["ONE"]; p = np.log(DAT["p"])
    for i, f in enumerate(FT):
        b = dict(f=f, never=True); J = [K(), K(back=True), K(**b), K(**b, held=3.), K(**b, ton=.5), K(**b, back=True)] + [K(al=a) for a, _ in AL] + [K(**b, al=a) for a, _ in AL]
        with ProcessPoolExecutor(4) as ex: R = dict(zip(J, ex.map(job, J)))
        g = grade(R, b); P(f"{f}: CLF5 {c[f'{f}|0']['S']:.2f}, voted by: {c[f'{f}|0']['where']}"); P(f"   mine: brief's rows {g['S']:.2f}; with back first and halos times alpha {g['extra']:.2f}; rows " + ", ".join(f"{k} {v:.2f}" for k, v in g["rows"].items()))
        S = {K(): np.exp(p[i, 0, 0]).mean(0), K(**b): np.exp((p[i, 0, 1] - p[i, 0, 0]).mean(0)) * np.exp(p[i, 0, 0]).mean(0)}
        for q, k in ((1, dict(held=3.)), (2, dict(ton=.5)), (3, dict(back=True))): S[K(**b, **k)] = np.exp((p[i, q, 1] - p[i, q, 0]).mean(0)) * S[K()]
        S[K(back=True)] = S[K()]; h = grade(S, b); P(f"   WGH1's stored widths through my score, brief's rows {h['S']:.2f}, main {h['main']:.2f}; with back first {h['extra']:.2f}; {h['where']}")
    open(HERE + "/b_check_never.out", "w").write("\n".join(L) + "\n")
