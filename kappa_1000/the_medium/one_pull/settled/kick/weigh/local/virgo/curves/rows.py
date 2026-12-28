"""Name, type, tilt and reach from Rubin's table 1. The speed column is cut off first."""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; S = str(H.parents[8] / '_external_data' / 'virgo_curves') + '/'; D = str(H.parent)
# Rubin's table 1: name, type, tilt, slit angle, rf/R25, distance from M87. The last column (speed) is cut off before anything is shown.
import gzip, io, re, sys, tarfile, csv
t=tarfile.open(fileobj=io.BytesIO(gzip.decompress(open(S + 'rubin1999_arxiv_9904050_source.tar.gz','rb').read()))); s=t.extractfile('Rubin.table1new.ps').read().decode('latin1'); w=re.findall(r'\(((?:[^()\\]|\\.)*)\)',s)
h=[x for x in w if 'rf/R25' in x][0]; a,b=h.index('rf/R25'),h.index('Vmax'); print(a,b); o=[]
for x in w:
    m=re.match(r'\s*(N|U|V)\s?(\d{3,5})\b',x)
    if m and len(x)>60:
        p=x[:b-1].split(); o.append((m[1]+m[2],x[8:22].strip(),x[29:33].strip(),p[-2],p[-1],(re.search(r'\d+\.\d+\s+\S+\s+(-?\d+)\b',x[20:]) or ['',''])[1]))
csv.writer(open(S + 'rubin_rows.csv','w')).writerows(o); print(len(o),o[23],[q for q in o if q[0] in('N4374','N4477')])
