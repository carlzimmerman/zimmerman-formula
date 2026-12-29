"""WPD5 A, looked at after the reading, no word: how often do made-up bright pairs whose masses are right give as low a ceiling as the real ones?"""
from close import *
cut = json.loads((EX / "line_bright.json").read_text())[0]; tot = []
for p in range(6, 12): c = np.array([ceil(d, cut) for d in np.load(EX / ("cal_bright_%d.npy" % p))]); tot.append(c); print("hidden %-5s stretch %.1f:" % KIND[p % 6], "ceiling at or under 1.019 in %d of 40, middle %.3f; the masses that would bring the middle to 1.019: %.3f of the formula" % ((c <= 1.019).sum(), np.median(c), 1.019 / np.median(c)))
print("all: %d of 240" % (np.concatenate(tot) <= 1.019).sum())
