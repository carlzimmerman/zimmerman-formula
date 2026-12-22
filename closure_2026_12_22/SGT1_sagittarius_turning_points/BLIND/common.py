# Blind repeat of SGT1: shared constants, coordinates, fields. Written from the frozen rules only.
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, json, math, numpy as np
GIVEN="given/"
WORK="work/"
KPC=3.0857e19; MSUN=1.989e30; GSI=6.674e-11
G=GSI*MSUN/KPC/1e6                 # kpc (km/s)^2 / Msun
GUNIT=KPC/1e6                      # m/s^2 -> (km/s)^2/kpc
TU=KPC/1e3/(1e6*365.25*86400)      # one time unit kpc/(km/s) in Myr
R0=8.122; Z0=0.0208; UVW=(12.9,245.6,7.78)
K=4.740470463533348                # km/s per (kpc mas/yr)
D2R=math.pi/180
def rotz(a):
    c,s=math.cos(a),math.sin(a); return np.array([[c,s,0],[-s,c,0],[0,0,1.]])
def rotx(a):
    c,s=math.cos(a),math.sin(a); return np.array([[1.,0,0],[0,c,s],[0,-s,c]])
# Law & Majewski 2010 / Majewski et al. 2003 Euler angles (zxz), Galactic -> Sgr stream
_phi,_th,_psi=(180+3.75)*D2R,(90-13.46)*D2R,(180+14.111534)*D2R
A_SGR=np.diag([1.,1.,-1.])@rotz(_psi)@rotx(_th)@rotz(_phi)
# J2000 equatorial -> Galactic
A_G=np.array([[-0.0548755604162154,-0.8734370902348850,-0.4838350155487132],
              [ 0.4941094278755837,-0.4448296299600112, 0.7469822444972189],
              [-0.8676661490190047,-0.1980763734312015, 0.4559837761750669]])
def unit(lon,lat): return np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],-1)
def lonlat(v): return np.degrees(np.arctan2(v[...,1],v[...,0]))%360, np.degrees(np.arcsin(np.clip(v[...,2]/np.linalg.norm(v,axis=-1),-1,1)))
def eq2gal(ra,dec): return lonlat(unit(np.radians(ra),np.radians(dec))@A_G.T)
def gal2sgr(l,b):  # returns Lambda (Majewski: grows along the trailing arm), Beta
    return lonlat(unit(np.radians(l),np.radians(b))@A_SGR.T)
def sgr2galvec(Lam,Beta): return unit(np.radians(Lam),np.radians(Beta))@A_SGR   # inverse = transpose
SUN=np.array([-math.sqrt(R0**2-Z0**2) if False else -R0,0.,Z0])
# debris plane
POLE=unit(np.array(275*D2R),np.array(-14*D2R))
def plane_axes(pole=POLE):
    # x axis: direction Sun->GC projected on the plane, y = pole x x
    ex=np.array([1.,0,0]); ex=ex-pole*(ex@pole); ex/=np.linalg.norm(ex); ey=np.cross(pole,ex); return ex,ey
EX,EY=plane_axes()
def rphi(X):
    X=np.asarray(X); return np.linalg.norm(X,axis=-1), np.degrees(np.arctan2(X@EY,X@EX))
def pos_from_lamtilde(lt,beta,d):
    """lt = 360 - Lambda (Belokurov 2014's direction: along the leading arm)."""
    return SUN+np.asarray(d)[...,None]*sgr2galvec(360-np.asarray(lt,float),np.asarray(beta,float))
