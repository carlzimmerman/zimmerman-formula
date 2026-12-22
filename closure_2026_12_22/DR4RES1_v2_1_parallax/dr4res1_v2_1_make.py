#!/usr/bin/env python3
"""DR4RES1 version 2.1: the deposited Gaia DR4 results note (version 2.0, 2 December 2026) with one omission put right. Writes the
note's source, its PDF and the archive of the correction lanes. Edits no deposited file and never contacts Zenodo.
  python3 -B dr4res1_v2_1_make.py
The source is version 2.0's source, read from the deposited archive (md5 checked), with the changes below and nothing else;
dr4res1_v2_1_audit.py checks that line by line. kappa = 1/2, 5.41 and L* FITTED. Adopts nothing.
"""
import hashlib, io, json, os, re, shutil, subprocess, sys, tempfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); KIT = os.path.join(ROOT, "closure_2026_12_02", "DR4RES1_results_deposit")
OLD_ZIP = os.path.join(KIT, "DR4RES1_archive_2026.zip"); OLD_TEX = "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_gaia_dr4_results_2026.tex"
NAME = "DR4RES1_gaia_dr4_results_2026"; TEX = os.path.join(HERE, NAME + ".tex"); ZIP = os.path.join(HERE, "DR4RES1_v2_1_correction_2026.zip"); MAN = os.path.join(HERE, "correction_manifest.json")
LANES = ["closure_2026_12_22/PZA1_star_by_star_parallax", "closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation"]; W3 = "closure_2026_12_02/DR4BLK1_bulk_transport/"
BOX = r"""\noindent\fbox{\parbox{0.97\textwidth}{\textbf{Version 2.1, 22 December 2026: something this note did not say.}
The wide-binary numbers below use Gaia's parallaxes as published. Gaia DR4 also gives a correction for each star's parallax
(\texttt{tentative\_parallax\_bias}, about $-0.06$ mas for these stars). The registered pipeline does not apply it, and version 2.0
did not say so. With the correction the pairs are about 1 per cent closer to us. The same 7,416 pairs through the same pipeline
then give:
\begin{center}\begin{tabular}{lcc}\toprule
$\hat\gamma$ and its statistical error & canonical & alt \\ \midrule
as registered (stands) & $1.1375\pm0.0475$ & $1.1575\pm0.0487$ \\
\textbf{with Gaia's correction} & $\mathbf{1.1100\pm0.0462}$ & $\mathbf{1.1450\pm0.0450}$ \\ \bottomrule
\end{tabular}\end{center}
\textbf{The registered values and labels do not change.} They were fixed by rules written before the data. If the registered systematic
errors are kept, the corrected values lie 1.78 (canonical) and 2.68 (alt) total errors above Newton. They reach neither registered
line, so the label would again be UNDECIDED on both footings. The correction was made after the data.\par
\textbf{Not redone with the correction:} the choice of the pairs, the systematic errors, the ratio $R$, the figures and the post hoc
section. The Milky Way results use no DR4 parallax.\par
\textbf{Settled since version 2.0:} the full comparison of the neighbour files, listed below as owed, finished on 3 December 2026. Both
files hold the same 5,734,681 rows for the 8,769 candidate pairs, with no difference in any value.\par
Quotations of the author's messages are left out of this version. Apart from that, the date line and one marked note, the text is
word for word that of version 2.0. Its archive and the two early notes stay with version 2.0 (DOI 10.5281/zenodo.24763220).}}\par\medskip
"""
def swap(t, a, b):
    if t.count(a) != 1: sys.exit(f"STOP: {t.count(a)} copies of {a[:60]!r}")
    return t.replace(a, b)
def edit(t):
    t = swap(t, r"Full results, the version after the early note's version \src{v11.version}{1.1}, built 2026-12-02T22:25Z.", "Version 2.1, 22 December 2026 (version 2.0: 2 December 2026).")
    t = swap(t, r"\section*{Page one, in plain words}", BOX + r"\section*{Page one, in plain words}"); t = swap(t, r"\textbf{What is still owed.} ", r"\textbf{What is still owed.} \emph{(Version 2.1: the comparison named here has finished; see the box above.)} ")
    t, a = re.subn(r"(described in the SBP1 record listed last\.) The owner's permission for this deposit, quoted from .*?''\.\n", r"\1" + "\n", t); t = swap(t, ", with the owner's words}\\label{sec:dep}", "}\\label{sec:dep}")
    t, b = re.subn(r"Each owner decision is quoted from its file; [^\n]*\n", "Each decision is listed by its file and heading.\n", t); t, c = re.subn(r"''\. Owner's words: ``[^\n]*\n", "''.\n", t); t, d = re.subn(r"(\\item \\texttt\{OWNER\\_APPROVAL\\_DR4\.md\}, the approval lines dated 2026-12-02): [^\n]*\n", r"\1." + "\n", t)
    t, e = re.subn(r"(\\item \\texttt\{OWNER\\_DECISION\\_2026-12-02[mn]\\_[A-Z\\_]*\.md\}), headed [^\n]*\n", r"\1 (theory work, not about these data)." + "\n", t)
    if (a, b, c, d, e) != (1, 1, 14, 1, 2): sys.exit(f"STOP: quotation edits {(a, b, c, d, e)}")
    return t
def old():
    zb = open(OLD_ZIP, "rb").read(); want = {f["name"]: f["md5"] for f in json.load(open(os.path.join(KIT, "DR4RES1_record_v2_0.json")))["files"]}
    if hashlib.md5(zb).hexdigest() != want["DR4RES1_archive_2026.zip"]: sys.exit("STOP: the archive on disk is not the one deposited with version 2.0")
    return zipfile.ZipFile(io.BytesIO(zb)).read(OLD_TEX).decode()
def main():
    open(TEX, "w").write(edit(old()))
    with tempfile.TemporaryDirectory() as d:
        shutil.copy(TEX, d); shutil.copytree(os.path.join(KIT, "figures"), os.path.join(d, "figures")); r = subprocess.run(["tectonic", os.path.join(d, NAME + ".tex")], capture_output=True, text=True)
        if r.returncode: sys.exit("STOP: tectonic\n" + r.stderr[-1500:])
        shutil.copy(os.path.join(d, NAME + ".pdf"), HERE)
    names = subprocess.run(["git", "-C", ROOT, "ls-files", *LANES, W3 + "w3_RESULT_FULL.md", W3 + "w3_spotcheck_FULL.out", W3 + "w3_full_missing_ids_FULL.json"], capture_output=True, text=True).stdout.split(); rows, buf = [], io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for n in sorted(names):
            b = subprocess.run(["git", "-C", ROOT, "show", "HEAD:" + n], capture_output=True).stdout
            if b != open(os.path.join(ROOT, n), "rb").read(): sys.exit(f"STOP: {n} differs from its committed copy")
            if b"/" + b"Users/" in b or b"github" + b".com/" in b: sys.exit(f"STOP: home path or repository URL in {n}")
            zi = zipfile.ZipInfo(n, date_time=(2026, 12, 22, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; z.writestr(zi, b); rows.append(dict(path=n, sha256=hashlib.sha256(b).hexdigest(), bytes=len(b)))
    open(ZIP, "wb").write(buf.getvalue()); json.dump(dict(count=len(rows), zip_md5=hashlib.md5(buf.getvalue()).hexdigest(), files=rows), open(MAN, "w"), indent=1); print(f"note written; archive of the correction lanes: {len(rows)} files, {len(buf.getvalue())} bytes")
if __name__ == "__main__": main()
