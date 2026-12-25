"""HBM4 second program: data, masses, radii, channel noise. Written from BRIEF.md alone."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ.setdefault(k,'1')
import numpy as np, pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(os.path.dirname(HERE))
PK=os.path.join(ROOT,'_external_data','hbm4','package'); WORK=os.path.join(ROOT,'_external_data','hbm4','work')
G=6.674e-11; MSUN=1.989e30; KPC=3.0857e19
A0={'canonical':9.3603e-11,'alt':1.1312e-10}
C10=np.log(10.)

def galactic(ra,dec):
    """J2000 equatorial to galactic (deg)."""
    a,d=np.radians(ra),np.radians(dec); ap,dp,l0=np.radians([192.85948,27.12825,122.93192])
    sb=np.sin(d)*np.sin(dp)+np.cos(d)*np.cos(dp)*np.cos(a-ap)
    l=l0-np.arctan2(np.cos(d)*np.sin(a-ap),np.sin(d)*np.cos(dp)-np.cos(d)*np.sin(dp)*np.cos(a-ap))
    return np.degrees(l)%360,np.degrees(np.arcsin(sb))

def noise_stats(v,f,cz,far=300.):
    """rms and median of line-free channels, outliers cut at 3.5 sigma, iterated."""
    m=(np.abs(v-cz)>far)&np.isfinite(f)
    for _ in range(20):
        med=np.median(f[m]); r=f[m].std(ddof=1); new=m&(np.abs(f-med)<3.5*r)
        if new.sum()==m.sum(): break
        m=new
    # a cut at 3.5 sigma of a normal takes 0.6 per cent off the rms
    return f[m].std(ddof=1)/0.99385,np.median(f[m]),m

def chan_index(v):
    dv=np.median(np.diff(v)); return np.concatenate([[0],np.cumsum(np.maximum(1,np.rint(np.diff(v)/dv)))]).astype(int)

def load():
    out={}
    for s in 'AC':
        t=pd.read_csv(os.path.join(PK,s+'.csv'))
        if s=='A':
            l,b=galactic(t.ra.values,t.dec.values); L,B=np.radians(l),np.radians(b); l1,b1=np.radians([264.021,48.253])
            ca=np.sin(B)*np.sin(b1)+np.cos(B)*np.cos(b1)*np.cos(L-l1)
            D=(t.cz.values+369.82*ca)/70.
            r=22.5-2.5*np.log10(t.fr.values)-2.165*t.ebv.values
            Mr=r-5*np.log10(D*1e6/10); Ms=0.77*10**(-0.4*(Mr-4.65))
            S=t.S.values; MHI=2.356e5*D**2*S; Rkpc=3*np.radians(t.ah_arcsec.values/3600)*D*1e3
        else:
            D=t.D_Mpc.values; MHI=10**t.logMHI.values; S=MHI/(2.356e5*D**2); Ms=10**t.logMstar.values; Rkpc=3*t.Re_kpc.values
        Mb=Ms+1.33*MHI; r50=0.664563806777217*0.5*10**(0.506*np.log10(MHI)-3.293)
        g=dict(id=t.id.values,cz=t.cz.values.astype(float),W50=t.W50.values.astype(float),q=t.q.values,S=S,D=D,MHI=MHI,Ms=Ms,Mb=Mb,
               R=Rkpc,r50=r50,xR=Rkpc/r50)
        gN=G*Mb*MSUN/(Rkpc*KPC)**2
        g['gN']=gN
        spec=[]; rms=[]; dv=[]; 
        for i,cz in zip(g['id'],g['cz']):
            z=pd.read_csv(os.path.join(PK,'spectra',i+'.csv')); v,f=z.v_kms.values,z.flux_mJy.values
            rr,med,m=noise_stats(v,f,cz); spec.append((v,f,m,med)); rms.append(rr); dv.append(np.median(np.diff(v)))
        g['spec']=spec; g['rms']=np.array(rms); g['dv']=np.array(dv)
        out[s]=g
    return out

def vlaw(g,a0):
    """speed (km/s) of the law at R for the point mass"""
    y=g['gN']/a0; gg=g['gN']*(0.5+np.sqrt(0.25+1/y)); return np.sqrt(gg*g['R']*KPC)/1e3

def sn(g,W): return (1000*g['S']/W)*np.sqrt(W/20)/(g['rms']*np.sqrt(g['dv']/10))

def correlation(d,nl=40):
    num=np.zeros(nl); den=np.zeros(nl); each=[]
    for s in 'AC':
        g=d[s]
        for (v,f,m,med),r in zip(g['spec'],g['rms']):
            ix=chan_index(v); n=ix[-1]+1; y=np.zeros(n); ok=np.zeros(n,bool); y[ix[m]]=(f[m]-f[m].mean())/f[m].std(); ok[ix[m]]=True
            c=np.array([ (y[:n-l]*y[l:]*(ok[:n-l]&ok[l:])).sum() for l in range(nl)]); k=np.array([(ok[:n-l]&ok[l:]).sum() for l in range(nl)])
            num+=c; den+=k; each.append(c/k)
    return num/den,np.array(each)

if __name__=='__main__':
    d=load(); r,e=correlation(d); np.set_printoptions(precision=3,suppress=True,linewidth=150)
    print('pooled correlation by lag',r); print('median',np.median(e,0)[:12]); print('spread',e.std(0)[:12])
    for s in 'AC':
        g=d[s]; print(s,'D',np.percentile(g['D'],[0,50,100]),'logMb',np.percentile(np.log10(g['Mb']),[0,50,100]),'R',np.percentile(g['R'],[0,50,100]),
          'xR',np.percentile(g['xR'],[0,50,100]),'gN/a0',np.percentile(g['gN']/9.36e-11,[0,50,100]),'Vlaw',np.percentile(vlaw(g,9.3603e-11),[0,50,100]),'SN',np.percentile(sn(g,g['W50']),[0,10,25,50,75,100]))
