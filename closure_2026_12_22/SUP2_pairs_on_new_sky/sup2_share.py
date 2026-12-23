"""SUP2 addendum A3: share of the pairs' lensing information on disk (positions only). python3 -B sup2_share.py [wait until this share] [or until this clock time, HHMM]"""
import numpy as np, glob, os, sys, time; W = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "sup2"); E = np.load(os.path.join(W, "info_map.npy"))
def share():
    h = np.zeros(49152, bool)
    for f in glob.glob(os.path.join(W, "raw", "*_*.npy")):
        if "tmp" not in f: a, b = os.path.basename(f)[:-4].split("_"); h[int(a):int(b) + 1] = True
    return (E * h).sum() / E.sum(), *((E * h).sum(1) / E.sum(1))
if len(sys.argv) > 1:
    while share()[0] < float(sys.argv[1]) and time.strftime("%H%M") < sys.argv[2]: time.sleep(20)
print(time.strftime("%H:%M"), "share of the information on disk: all %.3f, DESI pairs %.3f, SDSS pairs %.3f" % share())
