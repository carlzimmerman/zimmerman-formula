import pickle,sys,numpy as np
o=pickle.load(open('rows_%s.pkl'%'_'.join(sys.argv[1:]),'rb'))
print('%-52s %-14s %-6s %-16s %-24s %-16s %-16s %s'%('row','f','rich','in/out','law N=2 can/alt need','bl/red link0','sfr','words'))
for k,R in o.items():
    M=R['M']; l0,sf=R['col']['link0'],R['col']['sfr']; print('%-52s %.3f+-%.3f  %.2f  %.2f/%.2f  %.2f %.2f N %.1f %.1f | %.2f+-%.2f (j %.2f) %.2f+-%.2f (j %.2f) | %s / %s / %s'%(k,M['f'],M['e'],np.nansum(R['rich']*M['w']),R['in']['f'],R['out']['f'],R['law']['canonical'][3],R['law']['alt'][3],R['need']['canonical'][0],R['need']['alt'][0],l0['r'],l0['e'],l0['joint'],sf['r'],sf['e'],sf['joint'],R['word']['canonical'],R['word']['alt'],R['wcol']))
