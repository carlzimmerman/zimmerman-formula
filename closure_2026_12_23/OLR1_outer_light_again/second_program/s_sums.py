"""OLR1 second program, step 2: shear sums round the new places, with each lane's own loop and sources, in the lane's own format, in pieces of about a minute that are kept. Prints counts only.
python3 -W ignore -B s_sums.py LANE KIND [SECONDS]   stops by itself after SECONDS (55) and goes on where it stopped. LANE KIND = "check" "check": the loops round 1,500 lenses against the lanes' stored lens sums.
-> second_work/sums_LANE_KIND/*.npy. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s_common import *
import ctypes
LANE, KIND = sys.argv[1], sys.argv[2]; STOP = float(sys.argv[3]) if len(sys.argv) > 3 else 55.; T0 = time.time(); NT = 4
def kids():
    """the KiDS lanes: CLF5's blind loop (compiled there, in the copy) and FSK1's loop"""
    sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock", "blind")); import b_shear as B; F = B.F; G_ = F.legacy()
    LB = {t: ctypes.CDLL(os.path.join(EXT, "clf5_blind", f"loop_{d}.so")) for t, d in (("2", "0.2"), ("3", "0.3"))}; LF = {d: ctypes.CDLL(os.path.join(EXT, "fsk1", f"loop_{d}.so")) for d in ("0.2", "0.3")}
    def blind(t, r, d, z): return B.loop(LB[t], G_, r, d, z, NT)
    def main(k, r, d, z): o = F.run(LF[k], G_, r, d, z, F.DC(z), NT=NT); o[:, :2] *= F.KG2SUN; return o
    return blind, main
def decade():
    sys.path.insert(0, os.path.join(UP, "KWH2B_blind_light_on_a_second_sky")); import kwh2b_lib as K; return K.Decade()
if LANE == "check":
    g = np.random.default_rng(8); blind, main = kids(); Z = np.load(os.path.join(EXT, "clf5_blind", "lens.npz")); k = np.sort(g.choice(len(Z["z"]), 1500, False)); L = []
    for t in ("2", "3"): a, b = blind(t, Z["ra"][k], Z["de"][k], Z["z"][k]), np.load(os.path.join(EXT, "clf5_blind", f"sum_l{t}.npy"), mmap_mode="r")[k]; L.append(f"clf5b sources 0.{t} behind: largest difference to the stored lens sums, over the largest sum of its kind {max(np.abs(a[:, m] - b[:, m]).max() / np.abs(b[:, m]).max() for m in range(6)):.1e}")
    Z = np.load(os.path.join(EXT, "clf5", "lenses.npz")); q = np.load(os.path.join(EXT, "clf5", "sums.npz")); k = np.sort(g.choice(len(Z["z"]), 1500, False))
    for t in ("0.2", "0.3"): a, b = main(t, Z["ra"][k], Z["de"][k], Z["z"][k]), q["O" + t][k]; L.append(f"clf5 sources {t} behind: the same {max(np.abs(a[:, m] - b[:, m]).max() / np.abs(b[:, m]).max() for m in range(5)):.1e}")
    D = decade(); Z = np.load(os.path.join(EXT, "kwh2b", "lens.npz")); k = np.sort(g.choice(len(Z["z"]), 1500, False)); a, b = D.sums(Z["ra"][k], Z["de"][k], Z["z"][k]), np.load(os.path.join(EXT, "kwh2b", "sums.npz"))["O"][:, k]; L.append(f"kwh2b: the same {max(np.abs(a[:, :, m] - b[:, :, m]).max() / np.abs(b[:, :, m]).max() for m in range(4)):.1e}")
    print("\n".join(L)); open(os.path.join(HERE, "s_sums_check.out"), "w").write("\n".join(L) + "\n"); sys.exit()
DIR = os.path.join(WORK, f"sums_{LANE}_{KIND}"); os.makedirs(DIR, exist_ok=True); X = np.load(os.path.join(WORK, f"places_{LANE}_{KIND}.npz"))["X"]; Z = np.load(os.path.join(EXT, *dict(clf5b=("clf5_blind", "lens.npz"), clf5=("clf5", "lenses.npz"), kwh2b=("kwh2b", "lens.npz"))[LANE])); z = Z["z"]; assert len(X) == len(z) and np.isfinite(X).all()
def save(f, o): np.save(f + ".tmp.npy", o); os.replace(f + ".tmp.npy", f)
todo = [(t, b) for t in dict(clf5b=("2", "3"), clf5=("0.2", "0.3"), kwh2b=("",))[LANE] for b in range(0, 40, 4)]; name = lambda t, b: os.path.join(DIR, (f"sum_r{t}_{b:02d}.npy" if LANE == "clf5b" else f"R{t}_{b:02d}.npy")); todo = [q for q in todo if not os.path.exists(name(*q))]
if not todo: print("ALL DONE"); sys.exit()
if LANE == "kwh2b": D = decade()
else: blind, main = kids()
print(f"{LANE} {KIND}: {len(todo)} pieces to go; sources read, {time.time() - T0:.0f} s", flush=True); t1 = 0
for i, (t, b) in enumerate(todo):
    if i and time.time() - T0 + t1 > STOP: break
    s = time.time()
    if LANE == "clf5b": o = 0; o = sum(blind(t, X[:, k, 0], X[:, k, 1], z) for k in range(b, b + 4))
    else:
        o = None
        for k in range(b, b + 4):
            v = main(t, X[:, k, 0], X[:, k, 1], z) if LANE == "clf5" else D.sums(X[:, k, 0], X[:, k, 1], z)
            if o is None: o = np.zeros((2, *v.shape))
            o[k % 2] += v
    save(name(t, b), o); t1 = time.time() - s; print(f"  {os.path.basename(name(t, b))}: {t1:.0f} s", flush=True)
