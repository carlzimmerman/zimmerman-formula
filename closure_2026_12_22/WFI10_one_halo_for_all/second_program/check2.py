import model as MD; from common import *
np.set_printoptions(linewidth=180,suppress=True); bg=CA[:5].sum()/CA[6]
for c in range(3):
    for s in (0,2):
        z1,z2,mc=SH[s]; o=MD.hosts((z1,z2),CLS[c],mc=mc); print(CLS[c],SH[s],'share at |x|=2.5:',(np.abs(o['x'])>=2.5).mean().round(4))
        for a,b in ((-2.51,-2.49),(-2.49,-1.5),(-1.5,-.5),(-.5,.5),(.5,1.5),(1.5,2.6)):
            k=o['cen']&(o['x']>=a)&(o['x']<b); n=o['N'][k].mean(0); print('  x',a,b,k.sum(),'<lMh>',o['lMh'][k].mean().round(2),'near 30-500 less background',(n[:5].sum()-bg*n[6]).round(3),'raw near',n[:5].sum().round(3),'raw 700-1000',n[6].round(3),'signal 95-119 kpc',o['S'][k][:,2].mean().round(1),'at 700-1000',o['S'][k][:,-1].mean().round(1))
        k=~o['cen']; n=o['N'][k].mean(0); print('  satellites',k.sum(),(n[:5].sum()-bg*n[6]).round(3),n[6].round(3))
