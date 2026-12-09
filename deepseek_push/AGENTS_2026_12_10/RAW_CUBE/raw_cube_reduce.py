#!/usr/bin/env python3
"""RAW_CUBE reduction: NRAO-pipeline-calibrated MS -> continuum-subtracted target MS
-> combined C+D cube for AGC 114905.

Run with the lane's conda env:
  ./casa68/bin/python raw_cube_reduce.py listobs
  ./casa68/bin/python raw_cube_reduce.py split
  ./casa68/bin/python raw_cube_reduce.py image

Nothing here fabricates data: every step prints what CASA returns, and a failed step stops.
"""
import argparse
import glob
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
WORK = os.path.join(HERE, "work")
EBS = ["2244", "2245", "18584", "18585", "18586"]
FIELD_HINT = "AGC 114905"
VSYS_KMS = 5433.0          # 2024 A&A (from the global profile); used only to pick channels
RESTFREQ_HZ = 1420405751.0
C_KMS = 299792.458


def ms_of(eb):
    """Find the calibrated MS for an EB inside raw/<eb>/ (any depth)."""
    hits = []
    for root, dirs, files in os.walk(os.path.join(RAW, eb)):
        for d in dirs:
            if d.endswith(".ms") or d.endswith(".ms.cal"):
                hits.append(os.path.join(root, d))
        if root.endswith(".ms"):
            hits.append(root)
    hits = sorted(set(hits))
    return hits[0] if hits else None


def complete(eb):
    """True iff both big table files have been downloaded and marked done."""
    root = os.path.join(RAW, eb)
    n = 0
    for dirpath, _, files in os.walk(root):
        if "table.f23_TSM1.done" in files and "table.f17_TSM1.done" in files:
            n += 1
    return n > 0


def find_spw_with_line(vis):
    from casatools import ms as mstool
    ms = mstool()
    ms.open(vis)
    spws = ms.getspectralwindowinfo()
    best = None
    for sid, info in spws.items():
        f0 = info.get("Chan1Freq", 0.0)
        df = info.get("ChanWidth", 0.0)
        n = info.get("NumChan", 0)
        f_line = RESTFREQ_HZ / (1.0 + VSYS_KMS / C_KMS)
        if f0 - df / 2 <= f_line <= f0 + n * df:
            best = int(sid)
            print(f"  spw {sid}: {n} ch, {f0/1e6:.4f} MHz + {df/1e3:.4f} kHz/ch  -> contains HI")
        else:
            print(f"  spw {sid}: {n} ch, {f0/1e6:.4f} MHz (no line)")
    ms.close()
    return best


def listobs():
    from casatasks import listobs as lo
    for eb in EBS:
        if not complete(eb):
            print(f"[{eb}] incomplete; skipping")
            continue
        vis = ms_of(eb)
        if not vis:
            print(f"[{eb}] NO MS FOUND under {os.path.join(RAW, eb)}")
            continue
        print(f"\n===== {eb}: {vis} =====")
        lo(vis=vis, listfile=os.path.join(WORK, f"listobs_{eb}.txt"), verbose=False)
        spw = find_spw_with_line(vis)
        print(f"[{eb}] line spw = {spw}")


# Line-free continuum windows, in TOPO MHz. The line sits at ~1395.12 MHz (v_opt 5433 km/s);
# Doppler tracking and the barycentric shift move it by < 0.2 MHz between EBs. The window
# 1394.5-1395.8 MHz (about +-140 km/s) is excluded from the fit. FIX 2026-12-09: the first
# run used fitspec="0:446~606", i.e. the LINE channels, which subtracted the HI itself
# (integrated flux -0.04 Jy km/s); that cube is void.
FITSPEC = "0:1391.5~1394.5MHz;1395.8~1398.8MHz"
KEEPSPW = "0:1394.2~1396.1MHz"     # channels kept after continuum subtraction (disk)


def split(only=None, drop_raw=False):
    from casatasks import split as casasplit, uvcontsub
    for eb in EBS:
        if only and eb not in only:
            continue
        line = os.path.join(WORK, f"line_{eb}.ms")
        if os.path.exists(line):
            print(f"[{eb}] {line} exists; skipping")
            continue
        if not complete(eb):
            print(f"[{eb}] incomplete; skipping")
            continue
        vis = ms_of(eb)
        if not vis:
            print(f"[{eb}] NO MS FOUND")
            continue
        tgt = os.path.join(WORK, f"tmp_target_{eb}.ms")
        sub = os.path.join(WORK, f"tmp_sub_{eb}.ms")
        for d in (tgt, sub):
            if os.path.exists(d):
                shutil.rmtree(d)
        print(f"[{eb}] split target field (corrected column)", flush=True)
        casasplit(vis=vis, field=FIELD_HINT, spw="0", datacolumn="corrected",
                  outputvis=tgt, keepmms=False)
        print(f"[{eb}] uvcontsub fitspec={FITSPEC}", flush=True)
        uvcontsub(vis=tgt, outputvis=sub, fitspec=FITSPEC, fitorder=1, datacolumn="data")
        print(f"[{eb}] keep {KEEPSPW}", flush=True)
        casasplit(vis=sub, spw=KEEPSPW, datacolumn="data", outputvis=line, keepmms=False)
        shutil.rmtree(tgt)
        shutil.rmtree(sub)
        if drop_raw:
            shutil.rmtree(os.path.join(RAW, eb))
            print(f"[{eb}] raw MS removed (re-fetchable from the NRAO stage)", flush=True)
        print(f"[{eb}] wrote {line}", flush=True)


def image(only=None, threshold="1.5mJy", tag="CD"):
    from casatasks import tclean, exportfits, imhead
    lines = [os.path.join(WORK, f"line_{eb}.ms") for eb in EBS if not only or eb in only]
    lines = [s for s in lines if os.path.exists(s)]
    if not lines:
        sys.exit("no line MSes; run split first")
    print(f"tclean on {len(lines)} MSes: {[os.path.basename(x) for x in lines]}", flush=True)
    cube = os.path.join(WORK, f"agc114905_{tag}.cube")
    for ext in (".image", ".mask", ".model", ".pb", ".psf", ".residual", ".sumwt", ".weight"):
        if os.path.exists(cube + ext):
            shutil.rmtree(cube + ext)
    # 1394.45-1395.80 MHz BARY = v_opt ~5340-5630 km/s around 5433, 15.625 kHz (3.3 km/s)
    tclean(vis=lines, field=FIELD_HINT, specmode="cube", outframe="BARY",
           restfreq=f"{RESTFREQ_HZ}Hz",
           start="1394.45MHz", width="15.625kHz", nchan=86,
           imsize=[256, 256], cell="2arcsec",
           weighting="natural",
           deconvolver="multiscale", scales=[0, 3, 10],
           niter=30000, threshold=threshold, interactive=False,
           savemodel="none", imagename=cube)
    fits = os.path.join(WORK, f"agc114905_{tag}.cube.fits")
    exportfits(imagename=cube + ".image", fitsimage=fits, velocity=False, dropstokes=True,
               overwrite=True)
    summ = imhead(cube + ".image", mode="summary")
    if "restoringbeam" in summ:
        rb = summ["restoringbeam"]
    else:   # per-plane beams: take the median plane
        beams = summ["perplanebeams"]["beams"]
        keys = sorted(beams, key=lambda k: int(k.strip("*")))
        rb = beams[keys[len(keys) // 2]]["*0"]
    import json
    json.dump({"bmaj_arcsec": rb["major"]["value"], "bmin_arcsec": rb["minor"]["value"],
               "bpa_deg": rb["positionangle"]["value"], "cube": os.path.basename(fits)},
              open(os.path.join(WORK, "beam.json"), "w"), indent=1)
    print(f"wrote {fits}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["listobs", "split", "image"])
    ap.add_argument("--ebs", nargs="*", default=None)
    ap.add_argument("--drop-raw", action="store_true")
    ap.add_argument("--threshold", default="1.5mJy")
    ap.add_argument("--tag", default="CD")
    a = ap.parse_args()
    os.makedirs(WORK, exist_ok=True)
    if a.stage == "listobs":
        listobs()
    elif a.stage == "split":
        split(a.ebs, a.drop_raw)
    else:
        image(a.ebs, a.threshold, a.tag)
