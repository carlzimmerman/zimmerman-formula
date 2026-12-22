import sys; sys.path.insert(0,'.')
from lib import *
# slow independent ring means with real great-circle distances, 7x7 sub-pixels, for 12 galaxies
d=load(); G=np.load(H+'gal.npz'); g=np.random.default_rng(5); pick=g.choice(np.where(G['good'])[0],12,replace=False)
m=[np.memmap(f,dtype='>f4',mode='r',shape=(NROW,NCOL)) for f in MAPS]; S=7
for p in pick:
    j=G['i'][p]; ra,dec,z=d['ra'][j],d['dec'][j],d['z'][j]; ed=edges(np.array([z]))[0][:4]; rw=(ra+180)%360-180
    xc,yc=21600-120*rw,7559.5+120*dec-ROW0; h=int(ed[3]*120)+3; hx=int(h/np.cos(np.radians(dec)))+4
    yy=np.arange(int(yc)-h,int(yc)+h+2); xx=np.arange(int(xc)-hx,int(xc)+hx+2)
    o=(np.arange(S)+.5)/S-.5
    ys=(yy[:,None]+o).ravel(); xs=(xx[:,None]+o).ravel(); de=np.radians((ys+ROW0-7559.5)/120); al=np.radians((21600-xs)/120)
    c=np.sin(np.radians(dec))*np.sin(de)[:,None]+np.cos(np.radians(dec))*np.cos(de)[:,None]*np.cos(al-np.radians(rw))[None,:]
    th=np.degrees(np.arccos(np.clip(c,-1,1))); lo=0; r=[]
    for M in (0,1):
        a=np.array([m[M][y0,xx%NCOL] for y0 in yy],float); a=np.kron(a,np.ones((S,S))); lo=0
        for e in ed: q=(th>=lo)&(th<e); r.append(a[q].mean()); lo=e
    r=np.array(r); f=G['y'][p][:,:4].ravel(); print(round(z,3),'max |C - slow| /1e-8:',np.round(np.abs(r-f)/1e-8,1))
