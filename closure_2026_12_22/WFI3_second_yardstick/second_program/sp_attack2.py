"""WFI3 second program, attack rows that need new tables in Simba: star masses, hosts, isolation, depth, companions."""
from sp_attack_common import *
si=load_simba(C); B0=pickle.load(open(C+'/bs.pkl','rb')); nk=3
row('main again',si,B0,colour(B0,-si.gr))
print('-- (c) depth'); 
for dd in (1.,1.678,3.,5.,10.): 
    Lx=None; row('pairs within %.2f Mpc, same correction'%dd,si,B0,colour(B0,-si.gr),depth=dd)
row('full depth, floor taken off, no correction',si,B0,colour(B0,-si.gr),depth=None,cr=np.zeros(18)); row('trimmed, no correction added',si,B0,colour(B0,-si.gr),cr=np.zeros(18))
row('full depth, star formation',si,B0,colour(B0,si.ssfr),depth=None,cr=np.zeros(18))
print('-- (a) star masses')
s3=load_simba(C,mass='ms30'); B=build(s3,sky,nkeep=nk); row('star mass within 30 kpc, g-r',s3,B,colour(B,-s3.gr)); row('star mass within 30 kpc, star formation',s3,B,colour(B,s3.ssfr))
um=np.load(C+'/um.npz'); uc=um['upid']==-1; ulog=np.log10(um['osm']); Vu=(250/.678)**3
def centralmap(s):
    """centrals: number of centrals per volume matched to UniverseMachine's centrals (on DESI's scale); others: as centrals of the same number rule among non-centrals."""
    out={}
    for n,*_ in SAMPLES:
        o=sky[n]; mu=massmap(ulog,Vu,(o['grid'],o['n'])); m=np.empty(len(s.m))
        for k,ku in ((s.cen,uc),(~s.cen,~uc)):
            a=np.sort(mu[ku])[::-1]; nu=(np.arange(len(a))+1)/Vu; q=np.where(k)[0]; q=q[np.argsort(-s.m[q])]; m[q]=np.interp(np.log((np.arange(len(q))+1)/s.V),np.log(nu),a)
        out[n]=m
    return out
for sX,lb in ((si,'all star mass'),(s3,'within 30 kpc')):
    mf=centralmap(sX); B=build(sX,sky,nkeep=nk,mfix=mf); row('rank within centrals and within satellites, '+lb,sX,B,colour(B,-sX.gr)); row('   same, star formation',sX,B,colour(B,sX.ssfr))
print('-- companions heavier or lighter'); 
for cs in (-.15,.15,.3): B=build(si,sky,nkeep=nk,comp_shift=cs); row('companions %+.2f dex'%cs,si,B,colour(B,-si.gr))
print('-- (b) hosts'); B=build(si,sky,nkeep=nk,hostok=si.cen); row('hosts only if central in the catalogue',si,B,colour(B,-si.gr)); row('   same, star formation',si,B,colour(B,si.ssfr))
B=build(si,sky,nkeep=nk,depth_iso=True); row('isolation only within 2 Mpc in depth',si,B,colour(B,-si.gr))
B=build(si,sky,nkeep=1,frac=1.); row('every galaxy measured (no 80 per cent)',si,B,colour(B,-si.gr))
censhare=[(~si.cen[b['g']]).mean() for b in B0]; print('   hosts that are not centrals, share per sample',np.round(censhare,3))
