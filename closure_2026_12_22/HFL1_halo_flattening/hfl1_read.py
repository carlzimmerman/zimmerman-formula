"""HFL1: read the points of Figs. 6 (red) and 7 (blue) and the lens-mass histograms of Fig. B.1 of arXiv:2612.06413 from the images inside its PDF.
python3 -I hfl1_read.py FIG6.png FIG7.png FIGB1.png points.tsv masses.tsv     (images: pdfimages -png -f 10 -l 11 / -f 21 -l 21 paper.pdf)"""
import sys,numpy as np; from PIL import Image
XF=[161,936,1711,2486]; TOP=[(53,370),(775,1092),(1498,1815)]; BOT=[(370,687),(1092,1409),(1815,2132)]; RB=20*60**((np.arange(24)+.5)/24)   # frames in pixels; bin centres in kpc/h
DY,DX=np.mgrid[-13:14,-13:14]; RR=np.hypot(DY,DX); INN=RR<=7; OUT_=(RR>=10.5)&(RR<=12.5)
def ring(S,x,y):
    """how well a filled disc of the size of a plotted point sits at (x, y): share of coloured pixels inside minus share just outside"""
    i,j=int(round(y)),int(round(x)); q=S[max(i-13,0):i+14,max(j-13,0):j+14]
    return -9. if q.shape!=RR.shape else (q[INN]>.2).mean()-.5*(q[OUT_]>.2).mean()
def read(f,red,yl):
    a=np.asarray(Image.open(f).convert("RGB")).astype(float); C=((a[:,:,0]-(a[:,:,1]+a[:,:,2])/2)/139 if red else (a[:,:,2]-(a[:,:,0]+a[:,:,1])/2)/123); out=[]
    for i in range(3):
        for c in range(3):
            t0,t1=TOP[i]; b0,b1=BOT[i]; prev=None; h=b1-b0; u=(b0+b1)/2; P=[]
            for k,r in enumerate(RB):
                x=XF[c]+np.log(r/25)/np.log(48)*(XF[c+1]-XF[c])
                if x<XF[c]+9 or x>XF[c+1]-9: continue
                X=int(round(x)); on=C[b0+3:b1-2,X-1:X+2].mean(1)>.27; w=np.where(on)[0]; R=np.split(w,np.where(np.diff(w)>7)[0]+1); q=max(R,key=len); y0,y1=b0+3+q[0],b0+3+q[-1]
                cut=("t" if y0<=b0+5 else "")+("b" if y1>=b1-5 else ""); solid=float(np.median(C[y0:y1+1,X-1:X+2]))>.9
                lo,hi=(t0+8,t1-8) if prev is None else (max(t0+8,prev-20),min(t1-8,prev+45)); sc=[(ring(C,x,yy),yy) for yy in np.arange(lo,hi,1.)]; top=max(sc)[0]; best=(top,float(np.mean([y for v,y in sc if v>=top-.02]))); prev=best[1]
                P.append([i,c,r,(u-(y0+y1)/2)/h,(y1-y0-3)/2/h,cut or "-",int(solid),10**(np.log10(yl[1])-(best[1]-t0)/(t1-t0)*np.log10(yl[1]/yl[0])),best[0]])
            es=[p[4] for p in P if p[5]=="-" and p[6] and p[4]>.03]; em=float(np.median(es)) if es else np.nan
            for p in P:                                             # a bar cut by the frame: centre = seen end + usual length; a bar with no length seen is lost
                if p[4]<.6*em and p[5]=="-": p[3]=np.nan; p[4]=em
                elif p[5]=="t": p[3],p[4]=p[3]-p[4]+em,em
                elif p[5]=="b": p[3],p[4]=p[3]+p[4]-em,em
                elif p[5]=="tb": p[3],p[4]=np.nan,em
            out+=P
    return out
def masses(f):
    a=np.asarray(Image.open(f).convert("RGB")).astype(float); X=[131,906,1681,2456]; out=[]
    for t,C in (("red",(a[:,:,0]-(a[:,:,1]+a[:,:,2])/2)/139),("blue",(a[:,:,2]-(a[:,:,0]+a[:,:,1])/2)/123)):
        for c in range(3):
            for lm in np.arange(9.0,12.0,.025)+.0125:
                x=X[c]+(lm-8.5)/3.5*(X[c+1]-X[c]); v=[]
                for xx in range(int(x)-2,int(x)+4):
                    on=np.where(C[598:912,xx]>.5)[0]
                    if len(on)==0: v.append(0.); continue
                    s=[q for q in np.split(on,np.where(np.diff(on)>1)[0]+1) if len(q)<=6]
                    if s: v.append((915-598-np.mean(s[0]))*2e5/164)
                out.append((t,c,lm,np.median(v) if v else np.nan))
    return out
if __name__=="__main__":
    f=open(sys.argv[4],"w"); f.write("# type z_bin mass_bin r_kpc_per_h r_signal_1e6Msun_per_pc error cut_by_frame in_fit_range DeltaSigma_hMsun_per_pc2 ring_quality\n")
    for t,p in (("red",read(sys.argv[1],True,(2,200))),("blue",read(sys.argv[2],False,(.5,100)))):
        for q in p: f.write(f"{t} {q[0]} {q[1]} {q[2]:.3f} {q[3]:.4f} {q[4]:.4f} {q[5]} {q[6]} {q[7]:.3f} {q[8]:.2f}\n")
    f.close(); g=open(sys.argv[5],"w"); g.write("# type z_bin logM height_per_histogram_bin\n")
    for q in masses(sys.argv[3]): g.write(f"{q[0]} {q[1]} {q[2]:.4f} {q[3]:.0f}\n")
    g.close()
