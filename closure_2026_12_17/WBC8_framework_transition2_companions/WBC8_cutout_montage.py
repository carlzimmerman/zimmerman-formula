#!/usr/bin/env python3
"""Pan-STARRS1 cutout montage for companion candidates.

Each panel: 512 px (128 arcsec) PS1 i-band stack, North up / East left, centred on the
candidate; host A/B marked (from Gaia DR4 positions in the stage-A npz tables).
"""
import argparse
import io
import pathlib
import re
import subprocess
import urllib.parse
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent
NPZ = {
    "chae": HERE / "stage_A_chae.npz",
    "wave7A": HERE / "stage_A_wave7A_extra.npz",
    "nss": HERE / "stage_A_nss.npz",
}
PS = 0.25  # arcsec per pixel


def load_coords():
    out = {}
    for key, f in NPZ.items():
        if not f.exists():
            continue
        Z = np.load(f)
        sid = Z["source_id"].astype(np.int64)
        order = np.argsort(sid)
        ss = sid[order]
        out[key] = (ss, order, Z["ra"].astype(float), Z["dec"].astype(float))
    return out


def lookup(coords, key, sid):
    if key not in coords:
        return None, None
    ss, order, ra, dec = coords[key]
    i = int(np.searchsorted(ss, np.int64(sid)))
    if i >= len(ss) or ss[i] != sid:
        return None, None
    j = order[i]
    return float(ra[j]), float(dec[j])


CACHE = pathlib.Path(__file__).resolve().parent / "cutout_cache"
CACHE.mkdir(exist_ok=True)


def fetch_cutout(ra, dec):
    """Return (image, arcsec_per_pixel, survey)."""
    if dec > -30.0:  # PS1 coverage
        f = CACHE / f"ps1_{ra:.5f}_{dec:.5f}.jpg"
        url = ("https://ps1images.stsci.edu/cgi-bin/ps1cutouts?"
               + urllib.parse.urlencode({"pos": f"{ra:.6f} {dec:.6f}", "filter": "i", "size": 512}))
        for attempt in range(3):
            if f.exists() and f.stat().st_size > 2000:
                raw = f.read_bytes()
            else:
                html = subprocess.run(["curl", "-s", "-m", "90", url], capture_output=True, text=True).stdout
                m = re.search(r"fitscut\.cgi\?red=[^\"']*?autoscale=[^\"']*", html)
                if not m:
                    time.sleep(2)
                    continue
                img_url = "https://ps1images.stsci.edu/cgi-bin/" + m.group(0).replace("&amp;", "&")
                raw = subprocess.run(["curl", "-s", "-m", "120", img_url], capture_output=True).stdout
                try:
                    Image.open(io.BytesIO(raw)).convert("L")
                    f.write_bytes(raw)
                except Exception:
                    time.sleep(2)
                    continue
            try:
                img = np.asarray(Image.open(io.BytesIO(raw)).convert("L"), dtype=float)
                return img, PS, "PS1 i"
            except Exception:
                time.sleep(2)
    # southern / fallback: SkyView DSS2 Red, 128 arcsec field
    f = CACHE / f"dss2_{ra:.5f}_{dec:.5f}.jpg"
    url = ("https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl?"
           + urllib.parse.urlencode({"Position": f"{ra:.6f},{dec:.6f}", "Survey": "DSS2 Red",
                                     "Return": "JPEG", "Size": 128.0 / 3600.0, "Scaling": "Log"}))
    for attempt in range(4):
        if f.exists() and f.stat().st_size > 2000:
            raw = f.read_bytes()
        else:
            raw = subprocess.run(["curl", "-s", "-m", "120", "-o", "-", url], capture_output=True).stdout
        try:
            img = np.asarray(Image.open(io.BytesIO(raw)).convert("L"), dtype=float)
            if not f.exists():
                f.write_bytes(raw)
            return img, 128.0 / img.shape[0], "DSS2 Red"
        except Exception:
            time.sleep(2)
    return None, None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ncols", type=int, default=4)
    a = ap.parse_args()
    D = pd.read_csv(a.table)
    if "label" not in D.columns:
        D["label"] = D["wave"]
    coords = load_coords()
    n = len(D)
    ncols = min(a.ncols, n)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.6 * ncols, 3.75 * nrows))
    axes = np.atleast_1d(axes).ravel()
    for ax, (_, r) in zip(axes, D.iterrows()):
        ra, dec = float(r.ra_deg), float(r.dec_deg)
        img, pixscale, survey = fetch_cutout(ra, dec)
        ax.set_xticks([]); ax.set_yticks([])
        if img is None:
            ax.text(0.5, 0.5, "cutout\nunavailable", ha="center", va="center", fontsize=9)
            ax.set_title(str(r.label), fontsize=9)
            continue
        v1, v2 = np.percentile(img, [5, 99.5])
        ax.imshow(img, cmap="gray", vmin=v1, vmax=max(v2, v1 + 1), origin="upper")
        h, w = img.shape
        cx, cy = (w - 1) / 2.0, (h - 1) / 2.0
        half = 64.0 / pixscale
        ax.scatter([cx], [cy], s=220, facecolors="none", edgecolors="#19d3e6", lw=1.6)
        if "NSS" in str(r.origin):
            key = "nss"
        elif any(tok in str(r.origin) for tok in ("Chae", "low-acc", "framework")):
            key = "chae"
        else:
            key = "wave7A"
        for tag, col, sidc in (("A", "#ff9f1c", r.host_A_sid), ("B", "#ff5555", r.host_B_sid)):
            hra, hdec = lookup(coords, key, int(sidc))
            if hra is None:
                continue
            dx = -(hra - ra) * np.cos(np.radians(dec)) * 3600 / pixscale
            dy = -(hdec - dec) * 3600 / pixscale
            if abs(dx) <= half and abs(dy) <= half:
                ax.scatter([cx + dx], [cy + dy], s=90, marker="s", facecolors="none",
                           edgecolors=col, lw=1.4)
                ax.text(cx + dx + 6, cy + dy - 6, tag, color=col, fontsize=9, weight="bold")
        tier = getattr(r, "tier", "")
        ax.set_title(f"{r.label} [{tier}] {survey}  (G={float(r.G):.1f}, {float(r.sep_AU):.0f} AU)", fontsize=8.2)
    for ax in axes[n:]:
        ax.axis("off")
    fig.suptitle("PS1 i-band cutouts (128\" across, North up, East left); cyan circle = candidate, squares = host A/B", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.subplots_adjust(hspace=0.30, wspace=0.08)
    fig.savefig(a.out, dpi=170, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
