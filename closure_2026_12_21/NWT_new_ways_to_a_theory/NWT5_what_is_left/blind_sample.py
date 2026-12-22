# draws the 20 rows for the blind reader (fixed seed); no condition or effect shown
import random,os
h=os.path.dirname(os.path.abspath(__file__)); r=[l.split('\t') for l in open(h+'/PREMISES.tsv').read().split('\n')[1:] if l]
r=[x for x in r if x[1] in 'TS']; s=sorted(random.Random(20261221).sample(r,20),key=lambda x:x[0])
open(h+'/BLIND_SAMPLE.tsv','w').write('id\tplain statement\tscope claimed\tfile:line\n'+'\n'.join('\t'.join([x[0]]+x[2:5]) for x in s)+'\n')
