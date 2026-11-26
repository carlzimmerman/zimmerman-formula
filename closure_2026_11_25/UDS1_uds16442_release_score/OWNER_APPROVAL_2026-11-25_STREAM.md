# Owner approval, 2026-11-25: stream the UDS16442 spw27 cube

Asked in chat: approve streaming member.uid___A001_X3788_Xbfca.UDS16442_sci.spw27.cube.I.pbcor.fits
(ALMA programme 2024.1.00100.L, MOUS uid://A001/X3788/Xbfca, almascience.eso.org, 35,458,591,680 bytes)
and keeping only a cutout outside the repo. Owner's answer: "Yes, stream it".

HEAD check before streaming: HTTP 200, Content-Length 35458591680 (equal to the datalink listing). No process
over 1 GB with 1024 in its command line. The full cube is never written to disk; the cutout lives in
../_external_data/alma_release_2026_11_25/ (outside the repo).
