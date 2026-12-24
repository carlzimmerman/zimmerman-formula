import numpy as np
D='WORK/wbaudit/blind/'
K=4.74047; G=887.128  # AU km2/s2/Msun
MGt=np.array([-1,0.0,0.99,1.45,1.86,2.48,2.9,3.30,3.87,4.24,4.67,4.82,5.15,5.55,5.93,6.30,6.66,6.98,7.64,8.16,8.80,9.36,9.90,10.28,10.9,11.6,13.0,14.4,16])
Mt =np.array([3.8,2.9,2.30,2.05,1.85,1.61,1.45,1.33,1.18,1.08,1.00,0.98,0.94,0.88,0.82,0.78,0.73,0.70,0.63,0.57,0.50,0.44,0.39,0.35,0.28,0.225,0.162,0.102,0.08])
# colour of the main sequence at given M_G
CGt=np.array([0.99,1.86,2.48,3.30,3.87,4.24,4.67,5.15,5.55,5.93,6.30,6.66,6.98,7.64,8.16,8.80,9.36,10.28,11.6,13.0,14.4])
Ct =np.array([0.0,0.2,0.38,0.58,0.70,0.76,0.82,0.90,0.97,1.06,1.17,1.29,1.40,1.65,1.85,2.05,2.23,2.52,2.85,3.35,3.9])
def mass_ms(MG): return np.exp(np.interp(MG,MGt,np.log(Mt)))
def mg_of_mass(m): return np.interp(np.log(m),np.log(Mt[::-1]),MGt[::-1])
def mass(MG,c):
    m=mass_ms(MG)
    msc=np.interp(MG,CGt,Ct)
    ev=(MG<4.2)&(c>msc+0.12)          # turned off / giants
    m=np.where(ev,np.minimum(m,np.where(c>0.95,1.25,np.interp(MG,[2,3,4.2],[1.55,1.3,1.08]))),m)
    wd=(MG>9)&(c<msc-0.9)
    return np.where(wd,0.62,m)
def unit(ra,de):
    ra,de=np.radians(ra),np.radians(de);z=0*ra
    r=np.stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)],1)
    a=np.stack([-np.sin(ra),np.cos(ra),z],1); d=np.cross(r,a); return r,a,d
def load(which,offset=True):
    z=np.load(D+f'stars_{which}.npz'); g=lambda k:z[k].astype(float)
    p=[g(f'parallax{i}')-(g(f'parallax_offset{i}') if offset else 0) for i in(1,2)]
    e=[g(f'parallax_error{i}') for i in(1,2)]
    w=[1/x**2 for x in e]; plx=(p[0]*w[0]+p[1]*w[1])/(w[0]+w[1]); d=1000/plx
    F=[unit(g(f'ra{i}'),g(f'dec{i}')) for i in(1,2)]
    rv=[g(f'radial_velocity{i}') for i in(1,2)]; er=[g(f'radial_velocity_error{i}') for i in(1,2)]
    ww=[np.where(np.isfinite(a),1/(b**2+0.3**2),0) for a,b in zip(rv,er)]
    has=(ww[0]+ww[1])>0; RV=np.where(has,(np.nan_to_num(rv[0])*ww[0]+np.nan_to_num(rv[1])*ww[1])/np.where(has,ww[0]+ww[1],1),0)
    V=[K*d[:,None]/1000*(g(f'pmra{i+1}')[:,None]*F[i][1]+g(f'pmdec{i+1}')[:,None]*F[i][2])+RV[:,None]*F[i][0] for i in(0,1)]
    dV=V[1]-V[0]; mid=F[0][0]+F[1][0]; mid/=np.linalg.norm(mid,axis=1)[:,None]
    sep=F[1][0]-F[0][0]; th=2*np.arcsin(np.linalg.norm(sep,axis=1)/2)
    x=sep/np.linalg.norm(sep,axis=1)[:,None]; y=np.cross(mid,x)
    dot=lambda a,b:(a*b).sum(1)
    v=np.stack([dot(dV,x),dot(dV,y)],1)
    # raw difference in the same frame (component differences, north/east of star 1)
    dm=[g('pmra2')-g('pmra1'),g('pmdec2')-g('pmdec1')]
    ca,cd=dot(x,F[0][1]),dot(x,F[0][2]); ya,yd=dot(y,F[0][1]),dot(y,F[0][2])
    raw=K*d[:,None]/1000*np.stack([dm[0]*ca+dm[1]*cd,dm[0]*ya+dm[1]*yd],1)
    C=np.zeros((len(d),2,2))
    for i in(1,2):
        a,b,c=g(f'pmra_error{i}'),g(f'pmdec_error{i}'),g(f'pmra_pmdec_corr{i}')
        C[:,0,0]+=a*a;C[:,1,1]+=b*b;C[:,0,1]+=a*b*c;C[:,1,0]+=a*b*c
    R=np.stack([np.stack([ca,cd],1),np.stack([ya,yd],1)],1)
    Cv=(K*d/1000)[:,None,None]**2*(R@C@R.transpose(0,2,1))
    murel=np.hypot(*dm); smu=np.sqrt(dm[0]**2*C[:,0,0]+dm[1]**2*C[:,1,1]+2*dm[0]*dm[1]*C[:,0,1])/murel
    ths=th*206264.806; plx1=g('parallax1')
    lim=0.44428*plx1**1.5*ths**-0.5+2*smu
    gm=[g('phot_g_mean_mag1'),g('phot_g_mean_mag2')]
    col=[g('bp_rp1'),g('bp_rp2')]
    b=abs(g('b1'));AG=0.0
    MG=[m+5-5*np.log10(d) for m in gm]; M=[mass(m,c) for m,c in zip(MG,col)]
    s=ths*d; Mt_=M[0]+M[1]; vc=np.sqrt(G*Mt_/s)
    vt=np.stack([dot(V[0]+V[1],x),dot(V[0]+V[1],y)],1)/2
    srv=np.hypot(*[np.nan_to_num(a,nan=1e9) for a in er])
    if not has.all(): Cv+= ((~has)*(35*th)**2)[:,None,None]*np.array([[1,0],[0,0]])
    gN=1.32712e20*Mt_/(s*1.495979e11)**2
    return dict(u=v/vc[:,None],C=Cv/vc[:,None,None]**2,persp=(raw-v)/vc[:,None],umax=lim*K*d/1000/vc,
      s=s,d=d,vc=vc,M1=M[0],M2=M[1],G1=gm[0],G2=gm[1],MG1=MG[0],MG2=MG[1],c1=col[0],c2=col[1],gN=gN,zt=vt/vc[:,None]*th[:,None],srv=srv,ratio=murel/lim,sdisc=ths*1000/plx1,b=b)
if __name__=='__main__':
    for w in('near','far'):
        D_=load(w);q=[0,5,25,50,75,95,100]
        for k in('s','vc','M1','M2','umax','ratio','gN','srv'): print(w,k,np.percentile(D_[k],q).round(12 if k=='gN' else 3))
        print('sig_u',np.percentile(np.sqrt((D_['C'][:,0,0]+D_['C'][:,1,1])/2),q).round(3),'persp',np.percentile(np.hypot(*D_['persp'].T),q).round(3),'zt',np.percentile(np.hypot(*D_['zt'].T),q).round(3))
        h=np.histogram(np.log10(D_['s']),np.linspace(3.3,4.48,8))[0];print('logs hist',h, 'Mtot',np.percentile(D_['M1']+D_['M2'],q).round(2))
        ms=np.interp(D_['MG1'],CGt,Ct)
        for lo in range(0,12,1):
            i=(D_['MG1']>lo)&(D_['MG1']<lo+1);j=(D_['MG2']>lo)&(D_['MG2']<lo+1)
            if i.sum()>20: print(lo,i.sum(),j.sum(),np.percentile((D_['c1']-ms)[i],[10,50,90]).round(2),np.percentile((D_['c2']-np.interp(D_['MG2'],CGt,Ct))[j],[10,50,90]).round(2) if j.sum()>5 else '')
        print('wd',((D_['M2']==0.62)).sum(),(D_['M1']==0.62).sum())
