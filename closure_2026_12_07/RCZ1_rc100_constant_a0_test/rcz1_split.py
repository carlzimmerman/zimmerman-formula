"""RCZ1 split: Table B1 of Nestor Shachar et al. 2023 (ApJ 944, 78) -> inputs.csv and outcome.csv.

Run: python3 -I -B rcz1_split.py raw/apjaca9cft3_ascii.txt
Prints column names and row counts only (no values). Criteria: FROZEN_CRITERIA.md (6676184153).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import csv, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CITE = "# Source: Nestor Shachar et al. 2023, ApJ 944, 78 (arXiv 2209.12199), Table B1 (journal ASCII apjaca9cft3); derived by RCZ1"
VE = re.compile(r"^\s*([-+]?\d+(?:\.\d+)?)\s*\(\s*([-+]?\d+(?:\.\d+)?)\s*\)\s*$")
NUM = re.compile(r"^\s*([-+]?\d+(?:\.\d+)?)\s*$")


def ve(s):
    m = VE.match(s)
    return (m.group(1), m.group(2)) if m else (None, None)


def num(s):
    m = NUM.match(s)
    return m.group(1) if m else None


def main(path):
    lines = open(path, encoding="utf-8", errors="replace").read().split("\n")
    hdr_i = next(i for i, l in enumerate(lines) if l.startswith("Index\t"))
    hdr = lines[hdr_i].rstrip("\t").split("\t")
    print("header columns (%d):" % len(hdr), [re.sub(r"[\\${}]", "", h)[:40] for h in hdr])
    ins, outs, dropped = [], [], []
    for l in lines[hdr_i + 1:]:
        if not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 16:
            dropped.append(("short row", f[1] if len(f) > 1 else "?"))
            continue
        gid = f[1].strip()
        z = num(f[2]); lms = num(f[6])
        mb, mbe = ve(f[7]); bu, bue = ve(f[8]); re_, ree = ve(f[9])
        fd, fde = ve(f[10]); vc, vce = ve(f[11]); s0, s0e = ve(f[12])
        need = dict(z=z, logMbar=mb, logMbar_err=mbe, logMbul=bu, logMbul_err=bue, Re=re_, Re_err=ree, fDM=fd, fDM_err=fde)
        miss = [k for k, v in need.items() if v is None]
        if miss:
            dropped.append((gid, ",".join(miss)))
            continue
        ins.append([gid, z, lms if lms else "", mb, mbe, bu, bue, re_, ree])
        outs.append([gid, fd, fde, vc or "", vce or "", s0 or "", s0e or ""])
    with open(os.path.join(HERE, "inputs.csv"), "w", newline="") as fh:
        fh.write(CITE + "\n")
        w = csv.writer(fh)
        w.writerow(["id", "z", "logMstar", "logMbar", "logMbar_err", "logMbul", "logMbul_err", "Re_kpc", "Re_err_kpc"])
        w.writerows(ins)
    with open(os.path.join(HERE, "outcome.csv"), "w", newline="") as fh:
        fh.write(CITE + "\n")
        w = csv.writer(fh)
        w.writerow(["id", "fDM_Re", "fDM_Re_err", "Vcirc_Re_kms", "Vcirc_err_kms", "sigma0_kms", "sigma0_err_kms"])
        w.writerows(outs)
    print("inputs.csv columns: id,z,logMstar,logMbar,logMbar_err,logMbul,logMbul_err,Re_kpc,Re_err_kpc rows:", len(ins))
    print("outcome.csv columns: id,fDM_Re,fDM_Re_err,Vcirc_Re_kms,Vcirc_err_kms,sigma0_kms,sigma0_err_kms rows:", len(outs))
    print("dropped rows:", len(dropped), [d[0] + " (" + d[1] + ")" for d in dropped])


if __name__ == "__main__":
    main(sys.argv[1])
