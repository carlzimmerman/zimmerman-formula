"""LSS2, a look after the grade of set P's votes; it changes no word.
For each of the 26 satellites in the host (set P): the far and near points of its way through the five billion years,
the least distance reached, when its size first passes 2 times the lone body's, and its size after 1 billion years.
Reads the runs the grader read (_external_data/lss2/main). Run: python3 -B lss2_way.py > lss2_way.out
"""
import json, os, statistics
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "..", "..", "_external_data", "lss2", "main")
FAR = 140.0                                             # kpc; the host's settled charge ends at 117 (the frozen page), loose charge beyond

def turns(t, R, sign):
    """turning points of R(t) from the looks, with a parabola through three looks"""
    out = []
    for i in range(1, len(R) - 1):
        if sign * R[i] >= sign * R[i - 1] and sign * R[i] > sign * R[i + 1]:
            a, b, c = R[i - 1], R[i], R[i + 1]; den = a - 2 * b + c; x = 0.5 * (a - c) / den if den else 0.
            out.append((t[i] + x * (t[i + 1] - t[i]), b - 0.25 * (a - c) * x))
    return out

def main():
    names = sorted(f[:-len("_P_host.json")] for f in os.listdir(RUNS) if f.endswith("_P_host.json"))
    print("LSS2, set P, the 26 in the host: the way of each body. A look after the grade; it changes no word.")
    print("far and near points in kpc with the time in billion years; 'size' is the stars' half-light radius over the lone body's at the same look\n")
    last, puff = [], []
    for n in names:
        z = json.load(open(os.path.join(RUNS, n + "_P_host.json"))); a = json.load(open(os.path.join(RUNS, n + "_P_alone.json")))
        o, oa = z["out"], a["out"]; t = [x["t"] for x in o]; R = [x["R"] for x in o]
        far, near = turns(t, R, +1), turns(t, R, -1)
        size = [x["rh"] / y["rh"] for x, y in zip(o, oa)]
        over = next((tt for tt, s in zip(t, size) if s > 2), None)
        i1 = min(range(len(t)), key=lambda i: abs(t[i] - 1.0)); end = sum(size[-3:]) / 3
        ok = [f for f in far if over is None or f[0] < over]         # a far point after the body broke is that of what is left
        if ok: last.append(ok[-1][1] / R[0])
        puff.append((n, R[0], size[i1], end))
        print("%-17s asked near point %5.1f, start %5.1f, least distance %5.1f | far points %-28s | near points %-36s | size at 1: %.2f, at the end: %8.2f | size over 2 times %s"
              % (n, z["near"][1], R[0], min(R), " ".join("%.0f (%.1f)" % (r, tt) for tt, r in far) or "none seen", " ".join("%.0f (%.1f)" % (r, tt) for tt, r in near),
                 size[i1], end, ("from %.1f" % over) if over is not None else "never"))
    print("\nlast far point over the start (for a broken body the last before it broke), %d bodies with one: middle %.2f, least %.2f, largest %.2f" % (len(last), statistics.median(last), min(last), max(last)))
    out = [p for p in puff if p[1] > FAR]; inn = [p for p in puff if p[1] <= FAR]
    print("size after 1 billion years, the %d bodies that start beyond %.0f kpc: %s" % (len(out), FAR, ", ".join("%s %.2f" % (p[0], p[2]) for p in out)))
    print("size after 1 billion years, the %d that start inside it: %s" % (len(inn), ", ".join("%s %.2f" % (p[0], p[2]) for p in inn)))

if __name__ == "__main__":
    main()
