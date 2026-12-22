# quick look: does a molecular cloud inside the Milky Way's own layer get extra pull from the peaked law with the cut the star clusters ask for? Then k03's own mock slope.
from peak import *
G=4.30091e-3; KP=3.0857e16/1e6; FT={"canonical":(9.3603e-11*KP,84.4),"alt":(1.1312e-10*KP,89.5)}; Z=np.load("laws.npz")
law=[Law(3,Z["3"])]; ed=np.linspace(0,6000,301); rc=.5*(ed[1:]+ed[:-1]); ring=math.pi*np.diff(ed**2)
def ball(M,R): e=np.linspace(0,R,13); return ('ball',.5*(e[1:]+e[:-1]),M*np.diff(e**3)/R**3)
def disc(S,h): return ('disc',rc,ring*S,h)
# layers: near the Sun (stars 38 Msun/pc^2 with 300 pc, gas 13 with 120 pc) and three times that for the inner Galaxy, where most clouds are; and none
fr=np.array([.35,.6,.8,1.]); tw=np.array([.125,.225,.2,.1]); LM=np.array([4.,5.,6.,7.]); LR=np.array([10.,25.,60.,130.]); out={}
for ft,(a0,Lc) in FT.items():
    for lay,k in (("none",0.),("Sun",1.),("inner",3.)):
        for cut in (24.,Lc):
            B=np.zeros((len(LM),len(LR)))
            for i,lm in enumerate(LM):
                for j,R in enumerate(LR):
                    M=10**lm; C=[disc(38.,300.),disc(13.,120.),ball(M,R)]; W_=[[k,k,1.],[k,k,0.]] if k else [[0,0,1.]]
                    o=pulls(C,W_,law,fr*R,0.,G,[a0],cut,1500.,dls=.16)[0,:,0]; ex=o[0]-(o[1] if k else 0); gn=G*M*fr/R**2
                    w=fr**3; B[i,j]=1+(tw*ex*w).sum()/(tw*gn*w).sum()            # virial-weighted boost, weight r^3 for an even sphere
            out[ft,lay,cut]=B; print(ft,"layer",lay,"cut %.1f: boost of alpha_vir, rows M=1e4..1e7, columns R=10,25,60,130 pc"%cut); print(np.round(B,3),flush=True)
np.save("cloud.npy",out,allow_pickle=True)
