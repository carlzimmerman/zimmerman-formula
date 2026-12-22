# round two: 12 random new rows (S38 to S53) and 8 unread old T/S rows, fixed seed; no condition or effect shown
import random,os
h=os.path.dirname(os.path.abspath(__file__)); rd=lambda f:[l.split('\t') for l in open(h+'/'+f,encoding='utf8').read().split('\n')[1:] if l]
r=[x for x in rd('PREMISES.tsv') if x[1] in 'TS']; seen={x[0] for x in rd('BLIND_SAMPLE.tsv')}
new=[x for x in r if x[0][0]=='S' and int(x[0][1:])>=38]; old=[x for x in r if x not in new and x[0] not in seen]
g=random.Random(20261222); s=g.sample(new,12)+g.sample(old,8); g.shuffle(s)
out='id\tplain statement\tscope claimed\tfile:line\n'+'\n'.join('\t'.join([x[0]]+x[2:5]) for x in s)+'\n'
if os.path.exists(h+'/BLIND_SAMPLE_A1.tsv'): print('kept, already drawn')
else: open(h+'/BLIND_SAMPLE_A1.tsv','w',encoding='utf8').write(out)
print(len(new),'new',len(old),'unread old')
