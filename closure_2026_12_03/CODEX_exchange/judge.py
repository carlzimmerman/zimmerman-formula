"""Score both endpoints of each simulated history against population analogues."""
from pathlib import Path
import json
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rotation import compare as rotation

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'lensing'))
import physical as lens
from compare import checks as lens_checks

def evaluate():
    lens_checks()
    rotation.controls()
    s=rotation.load_sparc()
    obs=lens.run(["track","trade"])
    tracks={}
    for suite in ("track","trade"):
        p=HERE/suite
        a=dict(np.load(p/"snapshots.npz"))
        metrics=json.loads((p/"rotation.json").read_text())
        use=(a['r']>=10)&(a['r']<=30)
        r=a['r'][use]
        for i in range(0,len(metrics),4):
            assert list(a['z'][i:i+4])==[.3,.15,.05,0]
            key=str(a["name"][i]).rsplit('_z',1)[0]
            c=metrics[i]['config']
            label=(key.split('_')[0],c['amp'],int(abs(c['sigma'])),int(-c['field']-1),c['grid'])
            # Retain one copy of the reused control only after checking identity.
            profiles={k:a[k][i:i+4].copy() for k in ['mb','md','mfield','mex','compact']}
            if label in tracks:
                assert all(np.array_equal(v,tracks[label][0][k]) for k,v in profiles.items())
                continue
            compact=a['compact'][i+3]
            grav=rotation.G*sum(profiles[k][-1,use] for k in ('mb','md','mfield'))/r**2
            tracks[label]=(profiles,obs['snapshots'][str(a['name'][i])],compact,grav,metrics[i:i+4])
    assert len(tracks)==36
    rows=[]
    for label,(profiles,l,compact,grav,metrics) in tracks.items():
        foot,amp,sigma,eta,grid=label
        fixed=tracks[foot,amp,100,2,'base']
        out={'case':label,'compact':profiles['compact'][[0,3]].tolist(),
             'events':[int(x['collision_diagnostics'][0]) for x in (metrics[0],metrics[3])],
             'force_errors':[x['max_force_error'] for x in metrics]}
        for tag,ref in [('own',l),('fixed',fixed[1])]:
            stk=obs['stacks'][ref['cases']['central']['stack']]
            scores=lens.score(stk['data'],stk['cov'],l['prediction']['full'])
            v=rotation.compare(s,compact if tag=='own' else fixed[2],np.log10(r),
                               np.log10(rotation.G*compact/r**2),np.log10(grav))
            slopes=list(v['slope_error'].values())
            slope=float(np.median(slopes)) if slopes else None
            m=v['speed'].get('mean_dex')
            bias=10**m-1 if m is not None else None
            out[tag]=dict(lenses=stk['n'],Q=scores['full'],n=v['speed']['n'],
                slopes=len(slopes),slope=slope,bias=bias,
                matched_accel_dex=v['matched_acceleration'].get('mean_dex'),
                passes=bool(slope is not None and abs(slope)<=.10 and abs(bias)<=.10 and scores['full']<=24))
        rows.append(out)
    return rows,tracks,obs,s,r

def plot(path,tracks,obs,s,r):
    fig,ax=plt.subplots(1,2,figsize=(12,5.25))
    fig.subplots_adjust(left=.075,right=.97,top=.79,bottom=.26,wspace=.24)
    fig.text(.075,.942,'One halo history at two survey epochs',fontsize=17,weight='bold',color='#152b41')
    fig.text(.075,.882,'Example with the higher initial peak and vacuum-density calibration. Data are separate populations matched to the compact mass.',fontsize=10)
    def case(sigma,grid='base'):
        return tracks['canonical',1.8,sigma,2,grid]
    ref=case(100)
    names,(rad,v,stars,gas,b,c)=s
    ix=(abs(np.log10((stars+gas)/ref[2]))<=.05)&(b+c>0)
    for name in np.unique(names[ix]):
        k=ix&(names==name)
        ax[1].plot(rad[k],v[k],'.-',ms=3,lw=.85,color='#949ba4',zorder=1)
    rr=np.sqrt(lens.EDGES[3:-1]*lens.EDGES[4:])/1000.
    stack=obs['stacks'][ref[1]['cases']['central']['stack']]
    ax[0].errorbar(rr,stack['data']*rr,yerr=np.sqrt(stack['cov'].diagonal())*rr,
                   fmt='o',color='#656e79',lw=1.4,ms=4,capsize=2,zorder=1)
    ax[0].axhline(0,color='#888888',lw=.6)
    ax[0].set(xscale='log',xlabel='Projected radius (Mpc)',ylabel=r'$R\,\Delta\Sigma$  (Mpc $M_\odot$ pc$^{-2}$)')
    ax[0].set_xticks([.1,.2,.5,1,2,3],['0.1','0.2','0.5','1','2','3'])
    ax[1].set(xlim=(10,30),xlabel='Radius (kpc)',ylabel='Circular speed (km/s)')
    ax[0].set_title('Earlier   ·   KiDS lensing at z = 0.30',loc='left',fontsize=12)
    ax[1].set_title('Today   ·   SPARC rotation at z = 0',loc='left',fontsize=12)
    for sigma,name,color,style in [(100,'Strong exchange','#067984','-'),(30,'Weaker exchange','#8453a6','-.'),(0,'No exchange','#cb5418','--')]:
        line=case(sigma)
        ax[0].plot(rr,line[1]['prediction']['full']*rr,color=color,ls=style,lw=2)
        ax[1].plot(r,np.sqrt(line[3]*r),label=name,color=color,ls=style,lw=2)
    for axis in ax:
        axis.spines[['top','right']].set_visible(False)
        axis.grid(alpha=.15)
    fig.legend(*ax[1].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.52,.065),
               ncol=3,frameon=False)
    fig.text(.075,.031,f"Gray marks show {stack['n']:,} stacked lenses with jackknife errors and {len(np.unique(names[ix]))} individual disks. Lensing is scaled by radius to show the outer bins.",fontsize=9)
    fig.savefig(path,dpi=155)

if __name__=='__main__':
    output=Path(sys.argv[1])
    rows,tracks,obs,s,r=evaluate()
    (output/'scores.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    plot(output/'joint.png',tracks,obs,s,r)

