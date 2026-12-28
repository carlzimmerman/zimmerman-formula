"""How far out each of Rubin, Waterman and Kenney's curves goes (arXiv astro-ph/9904050, figure 4, vector plots). Distances only: the speed of a point is read past and never kept."""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; S = str(H.parents[8] / '_external_data' / 'virgo_curves') + '/'; D = str(H.parent)
# distances along the slit of every measured point of Rubin's major-axis curves, from the vector plots. The height of a point (the speed) is read past and thrown away.
import gzip, io, json, re, sys, tarfile
t=tarfile.open(fileobj=io.BytesIO(gzip.decompress(open(S + 'rubin1999_arxiv_9904050_source.tar.gz','rb').read()))); F=r'(-?[\d.]+)'; out={}
for n in 'abcd':
    s=t.extractfile(f'Rubin.fig4{n}new.ps').read().decode('latin1')
    pages=s.split('showpage') if s.count('showpage')>1 else [s]
    for ip,q in enumerate(pages):
        lab=[(float(m[1]),float(m[2]),m[3]) for m in re.finditer(F+r'\s+'+F+r'\s+[\d.]+\s+-?\d+\s+[\d.-]+\s+[\d.-]+\s+\((.*?)\)\s*putlabel',q)]
        dot=[float(m[1]) for m in re.finditer(F+r'\s+'+F+r'\s+[^\n]*DoDot',q)]; doty=[float(m[2]) for m in re.finditer(F+r'\s+'+F+r'\s+[^\n]*DoDot',q)]
        box=set()
        for m in re.finditer(F+r'\s+'+F+r'\s+M\s+'+F+r'\s+'+F+r'\s+L',q):
            a,b,c,d=map(float,m.groups())
            if a==c and abs(d-b)>60: box.add((a,min(b,d),max(b,d)))
        E=sorted(box); 
        for x,y,w in lab:
            if not re.match(r'(N|U|VCC )\d+$',w): continue
            L=[e for e in E if e[0]<x and e[1]<=y<=e[2]]; R=[e for e in E if e[0]>x and e[1]<=y<=e[2]]
            if not L or not R: print('no box',n,ip,w); continue
            l,r=L[-1],R[0]; 
            tick=sorted((X,T) for X,Y,T in lab if l[0]-3<=X<=r[0]+3 and l[1]-14<Y<l[1]-1 and re.match(r'-?\d+$',T))
            D=[X for X,Y in zip(dot,doty) if l[0]<=X<=r[0] and l[1]<=Y<=l[2]]
            out.setdefault(w.replace('VCC ','V'),[]).append(dict(fig=n,page=ip,box=(l[0],r[0],l[1],l[2]),tick=tick,x=D))
json.dump(out,open(S + 'reach.json','w')); print(len(out)); 
for k in ('N4374','N4477','N4321'):
    for p in out.get(k,[]): print(k,p['fig'],p['page'],p['box'],p['tick'][:8],len(p['x']))
print('panels per galaxy',{k:len(v) for k,v in out.items() if len(v)!=1}); print('without ticks',[k for k,v in out.items() if not all(p['tick'] for p in v)][:40])
