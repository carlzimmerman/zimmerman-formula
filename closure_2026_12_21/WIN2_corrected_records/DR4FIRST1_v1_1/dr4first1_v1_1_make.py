#!/usr/bin/env python3
"""DR4FIRST1 version 1.1: the deposited note of 3 December 2026 with one correction (section OCR1). Writes the note's
source, its PDF and the archive of the correction lane. It edits no deposited file and never contacts Zenodo.

  python3 -B dr4first1_v1_1_make.py

The source is version 1.0's source, read from the deposited archive (md5 checked), with the three replacements below and
nothing else; dr4first1_v1_1_audit.py undoes them and compares byte for byte. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
"""
import hashlib, io, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
KIT = os.path.join(ROOT, "closure_2026_12_03", "DR4FIRST1_first_measurements_kit")
OLD_ZIP = os.path.join(KIT, "DR4FIRST1_archive_2026.zip")
OLD_TEX = "DR4FIRST1/closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_gaia_dr4_first_measurements_2026.tex"
LANE = "closure_2026_12_21/OCR1C_corrected_parallax_gate"
TEX = os.path.join(HERE, "DR4FIRST1_gaia_dr4_first_measurements_2026.tex")
ZIP = os.path.join(HERE, "OCR1C_lane_2026.zip"); MAN = os.path.join(HERE, "OCR1C_lane_manifest.json")

BOX = r"""\noindent\fbox{\parbox{0.97\textwidth}{\textbf{Version 1.1, 21 December 2026: one number corrected.}
Section OCR1 of version 1.0 gave the Galaxy's rotation speed at the Sun, from Cepheids, as 240.2 +- 7.2 km/s.
That number is wrong. Of the 3,615 Cepheids behind it, 991 are not in the Milky Way. They lie more than 100 kpc away,
most of them in the fields of the Andromeda and Triangulum galaxies, and a step in our own distance code placed them
within a few parsecs of the Sun. Stars that far away barely move on the sky, so they returned the Sun's own velocity.
Without them the speed is \textbf{227.4 +- 6.9 km/s}; four ways of removing them give 226.8 to 228.1.\\[3pt]
No label of the section changes, on either footing. The RR Lyrae halo slope uses other stars and is not affected.
Separately, and for information: the distance check that failed on Gaia's raw parallaxes (0.785, allowed 0.93 to 1.07)
gives 1.034 with Gaia's own correction for each star; the section's word stays as frozen. The other 17 sections are word
for word those of version 1.0. The correction was found on 21 December 2026 (lane OCR1C, in the added archive). It was
made after the data and tests nothing new.}}

\medskip
"""
EDITS = [
    (r"\date{3 December 2026 \quad (note DR4FIRST1)}",
     r"\date{3 December 2026; version 1.1, 21 December 2026 \quad (note DR4FIRST1)}"),
    ("\\maketitle\n%%BEGIN PAGEONE\n", "\\maketitle\n" + BOX + "%%BEGIN PAGEONE\n"),
    (r"\item \q{Vc(R0) 240.2 +- 7.2: LFL1 LEVEL, MWB1 NOT DIAGNOSTIC (both footings).}" + "\n",
     r"\item \textbf{Withdrawn in version 1.1:} \q{Vc(R0) 240.2 +- 7.2: LFL1 LEVEL, MWB1 NOT DIAGNOSTIC (both footings).}"
     r" \textbf{Corrected: Vc(R0) 227.4 +- 6.9 km/s, with the same two labels on both footings} (first page)." + "\n"),
]


def main():
    want = {f["name"]: f["md5"] for f in json.load(open(os.path.join(KIT, "DR4FIRST1_record.json")))["files"]}
    zb = open(OLD_ZIP, "rb").read()
    if hashlib.md5(zb).hexdigest() != want["DR4FIRST1_archive_2026.zip"]:
        sys.exit("STOP: the archive on disk is not the one deposited with version 1.0")
    t = zipfile.ZipFile(io.BytesIO(zb)).read(OLD_TEX).decode()
    for a, b in EDITS:
        if t.count(a) != 1:
            sys.exit(f"STOP: {t.count(a)} copies of {a[:70]!r}")
        t = t.replace(a, b)
    open(TEX, "w").write(t)
    r = subprocess.run(["tectonic", TEX], capture_output=True, text=True)
    if r.returncode:
        sys.exit("STOP: tectonic\n" + r.stderr[-1500:])
    names = subprocess.run(["git", "-C", ROOT, "ls-files", LANE], capture_output=True, text=True).stdout.split()
    names.append("closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/CORRECTION_2026-12-21_OCR1C.md")
    rows, buf = [], io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for n in sorted(names):
            b = subprocess.run(["git", "-C", ROOT, "show", "HEAD:" + n], capture_output=True).stdout
            if b != open(os.path.join(ROOT, n), "rb").read():
                sys.exit(f"STOP: {n} differs from its committed copy")
            if b"/" + b"Users/" in b or b"github" + b".com/" in b:
                sys.exit(f"STOP: home path or repository URL in {n}")
            zi = zipfile.ZipInfo(n, date_time=(2026, 12, 21, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, b)
            rows.append(dict(path=n, sha256=hashlib.sha256(b).hexdigest(), bytes=len(b)))
    open(ZIP, "wb").write(buf.getvalue())
    json.dump(dict(count=len(rows), zip_md5=hashlib.md5(buf.getvalue()).hexdigest(), files=rows), open(MAN, "w"), indent=1)
    print(f"note written; archive of the correction lane: {len(rows)} files, {len(buf.getvalue())} bytes")


if __name__ == "__main__":
    main()
