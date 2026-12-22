"""Writes blind_report.md; the disc table comes from blind_pulls.tsv."""
import numpy as np
t=np.loadtxt("blind_pulls.tsv",skiprows=2)
rows="\n".join("| %d | %.5f | %.5f | %.3f | %.1f | %.3f | %.2f | %.1f | %+.2f |"%(r[0],r[1],r[2],r[3],r[4],r[5],abs(r[9])/r[2],100*r[12],r[15]) for r in t)
open("blind_report.md","w").write(open("blind_report_head.txt").read().replace("@@TABLE@@",rows))
