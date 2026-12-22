"""Read the vector curves of D'Souza+14 Fig. 3a,b."""
import fitz, json, numpy as np
p=fitz.open("../inputs/arxiv_1404.2123.pdf")[4]; D=p.get_drawings()
xd=np.log10(150/15.)
# x ticks: 10 kpc and 100 kpc ; y ticks: long ticks on the left axis
def ticks(lo,hi,ax):
    s=set()
    for g in D:
        r=g['rect']
        if g['type']=='fs' and lo<r.y0<hi:
            if ax=='y' and abs(r.x0-83.4)<.2 and r.width>1: s.add((round(r.y0,2),round(r.width,1)))
            if ax=='x' and r.width<.1 and r.height>1: s.add((round(r.x0,2),round(r.height,1)))
    return sorted(s)
print('y b',ticks(340,555,'y')); print('x b',ticks(340,555,'x'))
print('y a',ticks(100,312,'y')); print('x a',ticks(100,312,'x'))
def pts(g):
    P=[]
    for it in g['items']:
        if it[0]=='l':
            for q in it[1:]:
                if not P or (abs(P[-1][0]-q.x)+abs(P[-1][1]-q.y))>1e-6: P.append((q.x,q.y))
    return np.array(P)
yb=[t for t in ticks(340,555,'y') if t[1]>3]
if __name__=='__main__':
    for g in D:
        if g['type']=='s' and len(g['items'])==1 and g['rect'].width>5 and 217<g['rect'].x0<218: print('legend',g['color'],round(g['rect'].y0,1))
    for i in list(range(2,8))+list(range(56,68)): print(i,D[i]['color'],D[i]['dashes'],len(pts(D[i])))
def cal(i):
    P=pts(D[i])
    if i<20: R=10**(1+(P[:,0]-145.27)/ (266.32-238.93) *np.log10(1)) if 0 else 10**(1+(P[:,0]-145.27)*np.log10(2)/(192.1-145.27)); e=.25-(P[:,1]-128.13)*.05/47.41
    else: R=10**(1+(P[:,0]-135.46)/130.91); e=.25-(P[:,1]-368.23)*.05/47.41
    return R,e
if __name__=='__main__':
    # which value belongs to y=368.23? labels say 0.25 at y~368, 0.20 at 416
    names=['10.0','10.2','10.4','10.6','10.8','11.0+']; out={}
    for lab,s in (('3a all',2),('3b lowC',56),('3b highC',62)):
        for k,n in enumerate(names):
            R,e=cal(s+k); out[lab+' '+n]=[list(np.round(R,1)),list(np.round(e,3))]
            print(lab,n,' '.join(f'{r:.0f}:{x:.3f}' for r,x in zip(R,e)))
    json.dump({k:[list(map(float,v[0])),list(map(float,v[1]))] for k,v in out.items()},open('curves.json','w'))
