from lib import *
def frame(ra,de):
    a,d=np.radians(ra),np.radians(de)
    r=np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],1); e=np.stack([-np.sin(a),np.cos(a),0*a],1); n=np.stack([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],1); return r,e,n
def geom(S,D,rv_on=True,frame_on=True):
    r1,e1,n1=frame(S['ra1'],S['dec1']); r2,e2,n2=frame(S['ra2'],S['dec2']); k=4.74047*D['d']/1000
    R1,R2=S['radial_velocity1'].astype(float),S['radial_velocity2'].astype(float); w1,w2=S['radial_velocity_error1'].astype(float)**-2.,S['radial_velocity_error2'].astype(float)**-2.
    w1=np.where(np.isfinite(R1),w1,0);w2=np.where(np.isfinite(R2),w2,0); W=w1+w2; rv=np.where(W>0,(np.nan_to_num(R1)*w1+np.nan_to_num(R2)*w2)/np.maximum(W,1e-30),0)*rv_on
    V1=(S['pmra1'][:,None]*e1+S['pmdec1'][:,None]*n1)*k[:,None]; V2=(S['pmra2'][:,None]*e2+S['pmdec2'][:,None]*n2)*k[:,None]
    m=0.5*(V1+V2); rm=(r1+r2); rm/=np.linalg.norm(rm,axis=1)[:,None]; V=m-np.sum(m*rm,1)[:,None]*rm+rv[:,None]*rm
    p=lambda e,n: np.stack([np.sum(V*e,1),np.sum(V*n,1)],1)/k[:,None]
    return p(e1,n1)-p(e2,n2), (W>0).mean()
if __name__=="__main__":
  for s in ("near","far"):
    S=load(s); D=derive(S); b=fitD(D); show(s+" base",b)
    c,f=geom(S,D); c0,_=geom(S,D,rv_on=False)
    k=4.74047*D['d'][:,None]/1000
    print("  rv share",f,"corr size km/s med",np.median(np.hypot(*(c*k).T)),"rel to v, y<0.63:",np.median((np.hypot(*(c*k).T)/D['v'])[D['sep']>10]))
    show("  frame curvature removed (no RV)",fitD(derive(S,dm=D['dm']-c0)),b)
    show("  frame + RV removed",fitD(derive(S,dm=D['dm']-c)),b)
    # distances
    p1=S['parallax1']-S['parallax_offset1'];p2=S['parallax2']-S['parallax_offset2'];w1,w2=S['parallax_error1'].astype(float)**-2,S['parallax_error2'].astype(float)**-2
    dw=1000*(w1+w2)/(p1*w1+p2*w2); M=lambda d:sum(wbp.mass_of_MG(S['phot_g_mean_mag'+n]-5*np.log10(d/10)) for n in '12')
    v=D['v']/D['d']
    show("  s from weighted parallax",fit(*gv(D['th']*dw/1000,D['v'],D['M1']+D['M2'])),b)
    show("  all from weighted parallax",fit(*gv(D['th']*dw/1000,v*dw,M(dw))),b)
    # mass relations
    MGg=np.array([ .6,1.1,2.0,2.8,3.3,3.9,4.5,4.9,5.3,5.8,6.3,6.8,7.3,7.8,8.3,8.7,9.3,10.0,10.6,11.4]) 
    # Pecaut-Mamajek style table (M_G, mass)
    Mpm=np.array([2.4,2.05,1.75,1.50,1.40,1.25,1.13,1.03,.98,.90,.83,.77,.72,.67,.61,.57,.50,.40,.33,.24])
    f=lambda x: np.exp(np.interp(x,MGg,np.log(Mpm)))
    show("  Pecaut-Mamajek-like masses (recalled)",fitD(derive(S,mfun=f)),b)
    for nm,g in (("mass exponent M^1.1",lambda x: wbp.mass_of_MG(x)**1.1),("M^0.9",lambda x: wbp.mass_of_MG(x)**.9),("all masses +5%",lambda x: wbp.mass_of_MG(x)*1.05)):
        show("  "+nm,fitD(derive(S,mfun=g)),b)
