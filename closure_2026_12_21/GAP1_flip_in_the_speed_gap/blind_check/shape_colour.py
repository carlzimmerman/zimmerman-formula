import re,sys
src=open(__file__.replace('shape_colour','part5')).read().split("sets={")[0]; exec(src)
m=T['m']; f=np.isfinite(m)&(m<11.5); E=[10.6,10.9,11.1,11.3,11.5]
for n,c in(('all',T['ur']>-9),('red',T['ur']>2.2),('blue',T['ur']<=2.2)):
    s=Set(W,m,f&c,E)
    for k in('can_1000','alt_1000'): show('any mass, '+n,s,k,300 if k[0]=='c' and n!='blue' else 0)
json.dump(out,open(HERE+'shape_colour.json','w'),indent=1,default=float)
