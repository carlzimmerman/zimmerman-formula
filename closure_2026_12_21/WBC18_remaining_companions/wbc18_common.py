"""WBC18 shared helpers. Gaia ids are text everywhere: read as str, compared as str, written as str."""
import csv
import io
import math
import re
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WIN1 = ROOT / "closure_2026_12_21/WIN1_wins_and_publishing"
B262 = ROOT / "closure_2026_12_18/WBC14_wbc13_verification"
B98 = ROOT / "closure_2026_12_18/WBC16_wbc15_verification"
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
GAVO = "https://dc.g-vo.org/tap/sync"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
AGENT = "wbc18-catalogue-check"
EPOCH = 2017.5  # Gaia DR4 reference epoch
IDRE = re.compile(r"^\d{4,19}$")
RULER = re.compile(r"^-+(\t-+)*\s*$")  # the dashed line above the data of a VizieR text table


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, cols=None):
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.rename(path)


def num(x):
    return float(x) if x not in (None, "", "null", "NaN", "nan") else math.nan


def is_id(s):
    """A usable Gaia id: digits only. '4.27e+17', '123.0' and blanks are not ids."""
    return bool(s) and bool(IDRE.match(s))


def curl(args, timeout=120):
    r = subprocess.run(["curl", "-s", "-A", AGENT, "-m", str(timeout)] + args, capture_output=True, text=True, errors="replace")
    return r.stdout if r.returncode == 0 else ""  # a broken transfer counts as no answer


def tap(adql, url=ESA, tries=8, pause=10, timeout=300):
    """One small synchronous TAP query. Returns a list of text dicts, or None if the server never answered."""
    for a in range(tries):
        o = curl(["-X", "POST", url, "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
                  "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + adql], timeout)
        first = o.split("\n", 1)[0]
        if o and "<" not in first and "," in first or re.match(r"^[a-z_0-9\"]+\r?$", first or "<"):
            return list(csv.DictReader(io.StringIO(o)))
        time.sleep(pause * (a + 1))
    return None


def angsep(ra1, dec1, ra2, dec2):
    """Arcsec, haversine."""
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    h = math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2) ** 2
    return math.degrees(2 * math.asin(math.sqrt(min(1.0, max(0.0, h))))) * 3600


def move(ra, dec, pmra, pmdec, to_epoch, from_epoch=EPOCH):
    """Position moved with the proper motion (mas/yr) to another epoch; a missing motion counts as zero."""
    dt = to_epoch - from_epoch
    a = 0.0 if math.isnan(pmra) else pmra
    d = 0.0 if math.isnan(pmdec) else pmdec
    return ra + a * dt / 3.6e6 / math.cos(math.radians(dec)), dec + d * dt / 3.6e6
