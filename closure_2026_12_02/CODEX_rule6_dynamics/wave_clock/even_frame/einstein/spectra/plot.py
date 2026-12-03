"""Plot archived canonical primary spectra and fixed-parameter residuals."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

here=Path(__file__).resolve().parent
data=np.load(here/'spectra.npz')
ell=data['ell']
dust=data['canonical_dust_tight']
cases=[('own20',r'$10^{-20}$ eV','#b23d2c'),('own19',r'$3\times10^{-19}$ eV','#238a78'),
       ('own18',r'$10^{-18}$ eV','#345c9c')]
fig,axes=plt.subplots(3,2,figsize=(9.3,7),sharex=True,layout='constrained')
for i,field in enumerate(['TT','EE','TE']):
    left,right=axes[i]
    scale=(2.7255e6)**2
    left.plot(ell,scale*dust[:,i],label='Dust reference',color='#242936',lw=1.6)
    norm=dust[:,i] if i<2 else np.sqrt(dust[:,0]*dust[:,1])
    for key,name,color in cases:
        case=data['canonical_'+key+'_tight']
        left.plot(ell,scale*case[:,i],color=color,lw=1.0,alpha=.85,label=name)
        right.plot(ell,100*(case[:,i]-dust[:,i])/norm,color=color,lw=1.0,label=name)
    left.set_ylabel(field+r' $D_\ell$ ($\mu$K$^2$)')
    right.axhline(0,lw=.5,color='.6')
    if i==0:
        left.set_title('Primary temperature and polarization')
        right.set_title('Difference from dust (%)')
    for panel in (left,right):
        panel.spines[['top','right']].set_visible(False)
        panel.grid(axis='y',alpha=.22)
    if i==2:
        left.set_xlabel(r'Multipole $\ell$');right.set_xlabel(r'Multipole $\ell$')
axes[0,0].legend(frameon=False,fontsize=8,ncol=2,loc='upper right')
fig.savefig(here/'primary.png',dpi=170)
