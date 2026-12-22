# the real stream's latitude: mean and spread per longitude range, stars within 2 sigma of the fitted distance, Gaussian on a flat background over |B|<20
from data2 import *
from scipy.optimize import minimize
from scipy.special import erf
def gfit(b,W=20.):
    def nll(p): f=1/(1+np.exp(-p[0])); m,s=p[1],np.exp(p[2]); n=0.5*(erf((W-m)/s/1.41421)-erf((-W-m)/s/1.41421)); return -np.sum(np.log(f*np.exp(-0.5*((b-m)/s)**2)/s/2.50663/n+(1-f)/(2*W)))+(50*(p[2]-math.log(15))**2 if p[2]>math.log(15) else 0)
    best=min((minimize(nll,[0.5,m0,math.log(s0)],method="Nelder-Mead") for m0 in (-3,0,3) for s0 in (2.5,6)),key=lambda r:r.fun); return 1/(1+np.exp(-best.x[0])),best.x[1],np.exp(best.x[2])
if __name__=="__main__":
    out={}
    for arm in 'LT':
        cen=np.load(WORK+"sky_%s.npz"%arm)['cen']
        for i in range(0,len(cen)-1,2):
            bs=[]
            for q in cen[i:i+2]: k=(np.abs(B)<20)&(np.abs(lt-q[0])<=2.5)&(np.abs(d-q[3])<2*min(q[4],6.)); bs.append(B[k])
            b=np.concatenate(bs); f,m,s=gfit(b); print("sky",arm,"lt %.0f-%.0f n %d stream part %.2f <B> %.1f sigma_B %.1f"%(cen[i][0]-2.5,cen[i+1][0]+2.5,len(b),f,m,s)); out["%s%.0f"%(arm,cen[i][0])]=(m,s)
    json.dump(out,open(WORK+"width_sky.json","w"))
