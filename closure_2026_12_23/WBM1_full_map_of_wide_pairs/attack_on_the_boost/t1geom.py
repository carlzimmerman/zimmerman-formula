import numpy as np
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
