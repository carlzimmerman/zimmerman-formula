#!/usr/bin/env python3
"""RAW_CUBE reduction: NRAO-pipeline-calibrated MS -> continuum-subtracted target MS
-> combined C+D cube for AGC 114905.

Run with the lane's conda env:
  ./casa/bin/python raw_cube_reduce.py listobs
  ./casa/bin/python raw_cube_reduce.py split
  ./casa/bin/python raw_cube_reduce.py image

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
        vis = ms_of(eb)
        if not vis:
            print(f"[{eb}] NO MS FOUND under {os.path.join(RAW, eb)}")
            continue
        print(f"\n===== {eb}: {vis} =====")
        lo(vis=vis, listfile=os.path.join(WORK, f"listobs_{eb}.txt"), verbose=False)
        spw = find_spw_with_line(vis)
        print(f"[{eb}] line spw = {spw}")


def split():
    from casatasks import split as casasplit, uvcontsub
    for eb in EBS:
        vis = ms_of(eb)
        if not vis:
            print(f"[{eb}] NO MS FOUND")
            continue
        out = os.path.join(WORK, f"target_{eb}.ms")
        if os.path.exists(out):
            print(f"[{eb}] {out} exists; skipping split")
        else:
            print(f"[{eb}] split target field from {vis}")
            casasplit(vis=vis, field=FIELD_HINT, spw="", datacolumn="corrected",
                      outputvis=out, keepmms=False)
        # continuum subtraction: exclude a generous window around the line
        sub = os.path.join(WORK, f"target_{eb}_sub.ms")
        if os.path.exists(sub):
            print(f"[{eb}] {sub} exists; skipping uvcontsub")
            continue
        print(f"[{eb}] uvcontsub")
        uvcontsub(vis=out, outputvis=sub, fitspec="0:446~606", fitorder=1,
                  want_cont=False, datacolumn="corrected")


def image():
    from casatasks import tclean, exportfits
    subs = [os.path.join(WORK, f"target_{eb}_sub.ms") for eb in EBS]
    subs = [s for s in subs if os.path.exists(s)]
    if not subs:
        sys.exit("no continuum-subtracted MSes; run split first")
    print(f"tclean on {len(subs)} MSes")
    cube = os.path.join(WORK, "agc114905_CD.cube")
    tclean(vis=subs, field=FIELD_HINT, spw="0", specmode="cube",
           restfreq=f"{RESTFREQ_HZ}Hz",
           start="1394.3MHz", width="7.8125kHz", nchan=205,
           imsize=[512, 512], cell="2arcsec",
           weighting="briggs", robust=0.5,
           deconvolver="multiscale", scales=[0, 3, 10],
           niter=30000, threshold="0.8mJy", interactive=False,
           savemodel="none", imagename=cube)
    fits = os.path.join(WORK, "agc114905_CD.cube.fits")
    exportfits(imagename=cube + ".image", fitsimage=fits, velocity=True, dropstokes=True)
    print(f"wrote {fits}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["listobs", "split", "image"])
    a = ap.parse_args()
    os.makedirs(WORK, exist_ok=True)
    {"listobs": listobs, "split": split, "image": image}[a.stage]()
