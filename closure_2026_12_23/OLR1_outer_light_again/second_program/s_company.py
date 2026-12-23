"""OLR1 second program, beside the page, no vote: do the places stand where the lenses stand? DESI targets and the share of unread ones within 0.25 degrees of the lenses and of 3 places each. Counts only.
python3 -W ignore -B s_company.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s_common import *
c = catalogue(); X = uv(c["ra"], c["de"]); TA, TU = cKDTree(X), cKDTree(X[~c["ms"]]); R = 2 * np.sin(np.radians(.25) / 2); L = []
for nm in ("clf5b", "kwh2b"):
    Z = np.load(os.path.join(EXT, *dict(clf5b=("clf5_blind", "lens.npz"), kwh2b=("kwh2b", "lens.npz"))[nm]))
    for lab, x in (("lenses", uv(Z["ra"], Z["de"])),) + tuple((k, uv(*np.load(os.path.join(WORK, f"places_{nm}_{k}.npz"))["X"][:, :3].reshape(-1, 2).T)) for k in ("rule", "plain")):
        a, u = np.array(TA.query_ball_point(x, R, return_length=True)), np.array(TU.query_ball_point(x, R, return_length=True)); L.append(f"{nm} {lab}: targets within 0.25 degrees, mean {a.mean():.0f}, median {np.median(a):.0f}, below 100 {np.mean(a < 100):.3f}; unread among them, all together {u.sum() / a.sum():.3f}, mean number {u.mean():.1f}")
print("\n".join(L)); open(os.path.join(HERE, "s_company.out"), "w").write("\n".join(L) + "\n")
