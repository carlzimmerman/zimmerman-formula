import json,os,numpy as np
r=json.load(open('main.json')); V={}
desc={'u1':'Simba turning galaxies only','u2':'UniverseMachine most star-forming only','u3':'no halo freedom','u4':'halo freedom doubled','u5':'above 10^10 only','u6':'SDSS star masses (McGaugh)','u7':'ring at 0.7','u8':'ring at 1.4','u9':'Simba 30 kpc comoving','u10':'tilt error 4 deg','u11':'error of the spread doubled'}
out={'test':'DSC2 A2 blind repeat','discs_used':r['n'],'sample_all':3643,'bins_lower_edge':[9.5,9.75,10,10.25,10.5,10.75,11,11.25],'discs_per_bin':[195,305,501,575,689,631,338,77],'main':{},'variants':{},'fragile':{}}
for f in ['canonical','alt']:
    m=r[f]; o={'lane_word':m['lane'],'law':{k:m['law'][k] for k in ['C','e','line','med','s','smin','shifts','cost']}}
    for k in ['simba','um']:
        q=m[k]; o[k]={x:q[x] for x in ['word','G','sky_range','law_range','C','e','line','pen','med','s','smin','shifts','cost']}
    o['law_C_below_share_of_law_true_samples']=m['pfit_law']; out['main'][f]=o
for u in desc:
    p='var_%s.json'%u
    if not os.path.exists(p): print('missing',u); continue
    v=json.load(open(p)); out['variants'][u]={'what':desc[u]}
    for f in ['canonical','alt']: out['variants'][u][f]={'lane_word':v[f]['lane'],'G_simba':v[f]['simba']['G'],'word_simba':v[f]['simba']['word'],'G_um':v[f]['um']['G'],'word_um':v[f]['um']['word'],'e':[v[f]['law']['e'],v[f]['simba']['e'],v[f]['um']['e']],'law_range_simba':v[f]['simba']['law_range'],'sky_range_simba':v[f]['simba']['sky_range']}
for f in ['canonical','alt']:
    out['fragile'][f]=[u for u in out['variants'] if out['variants'][u][f]['lane_word']!=r[f]['lane']]
F=json.load(open('fast.json'))
for k in F: F[k].pop('cost',None) if k.startswith('e at') else None
out['choices_and_attacks']=F; out['G_at_one_shared_star_mass_error']=json.load(open('g_at_e.json'))
out['before_restart_not_rerun']={'q0 0.15':{'simba':[-2.4,-8.8],'um':[30.5,24.1]},'width/(1+z)':{'simba':[-2.8,-10.0],'um':[35.0,27.8]},'sharpened prior':{'simba':[-2.9,-9.6],'um':[35.3,28.6]}}
out['adopts']='nothing; information only; kappa = 1/2, 5.41 and L* fitted'
if os.path.exists('nonlin.out'): out['nonlinear_check']=open('nonlin.out').read().strip().split('\n')
json.dump(out,open('blind_result.json','w'),indent=1)
for u,v in out['variants'].items(): print(u,'|',*['%s simba %+.1f um %+.1f |'%(v[f]['lane_word'],v[f]['G_simba'],v[f]['G_um']) for f in ['canonical','alt']])
print(out['fragile'])
