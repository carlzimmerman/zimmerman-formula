"""RCR1 split: Table B1 of Nestor Shachar et al. 2023 (ApJ 944, 78) -> inputs.csv (halo-free inputs) and outcome.csv.

Run: python3 -I -B rcr1_split.py <path to apjaca9cft3_ascii.txt>   (RCZ1's untracked raw copy, sha256 0e1f7a2b...bee6)
Prints column names and row counts only (no values). Criteria: RCR1_CRITERIA.md.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import csv, hashlib, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SHA = "0e1f7a2b78e8df321abcb35e379e8905b1e3dcce67363613943320de2682bee6"
CITE = "# Source: Nestor Shachar et al. 2023, ApJ 944, 78 (arXiv 2209.12199), Table B1 (journal ASCII apjaca9cft3); derived by RCR1"
VE = re.compile(r"^\s*([-+]?\d+(?:\.\d+)?)\s*\(\s*([-+]?\d+(?:\.\d+)?)\s*\)\s*$")
NUM = re.compile(r"^\s*([-+−]?\d+(?:\.\d+)?)\s*$")


def ve(s):
    m = VE.match(s)
    return (m.group(1), m.group(2)) if m else (None, None)


def num(s):
    m = NUM.match(s.replace("−", "-"))
    return m.group(1).replace("−", "-") if m else None


def main(path):
    raw = open(path, "rb").read()
    h = hashlib.sha256(raw).hexdigest()
    if h != SHA:
        sys.exit("sha256 mismatch: " + h)
    lines = raw.decode("utf-8", errors="replace").split("\n")
    hdr_i = next(i for i, l in enumerate(lines) if l.startswith("Index\t"))
    ins, outs, dropped = [], [], []
    for l in lines[hdr_i + 1:]:
        if not l.strip():
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 16:
            dropped.append(("short row", f[1] if len(f) > 1 else "?"))
            continue
        gid = f[1].strip()
        z = num(f[2]); dms = num(f[5]); lms = num(f[6])
        mb, mbe = ve(f[7]); bu, bue = ve(f[8]); re_, ree = ve(f[9])
        vc, vce = ve(f[11])
        need = dict(z=z, dMS=dms, logMstar=lms, logMbar_kin=mb, logMbul_kin=bu, Re=re_, Re_err=ree, Vcirc=vc, Vcirc_err=vce)
        miss = [k for k, v in need.items() if v is None]
        if miss:
            dropped.append((gid, ",".join(miss)))
            continue
        ins.append([gid, z, dms, lms, re_, ree, mb, mbe, bu])
        outs.append([gid, vc, vce])
    with open(os.path.join(HERE, "inputs.csv"), "w", newline="") as fh:
        fh.write(CITE + "\n")
        w = csv.writer(fh)
        w.writerow(["id", "z", "dlogSFR_MS", "logMstar_SED", "Re_kpc", "Re_err_kpc", "logMbar_kin", "logMbar_kin_err", "logMbul_kin"])
        w.writerows(ins)
    with open(os.path.join(HERE, "outcome.csv"), "w", newline="") as fh:
        fh.write(CITE + "\n")
        w = csv.writer(fh)
        w.writerow(["id", "Vcirc_Re_kms", "Vcirc_err_kms"])
        w.writerows(outs)
    print("inputs.csv rows:", len(ins), " outcome.csv rows:", len(outs))
    print("dropped rows:", len(dropped), [d[0] + " (" + d[1] + ")" for d in dropped])


if __name__ == "__main__":
    main(sys.argv[1])
