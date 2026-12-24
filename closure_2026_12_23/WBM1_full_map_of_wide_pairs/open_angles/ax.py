import sys,re
t=sys.stdin.read()
for e in re.findall(r'<entry>(.*?)</entry>',t,re.S):
  g=lambda k:re.sub(r'\s+',' ',re.search('<%s[^>]*>(.*?)</%s>'%(k,k),e,re.S).group(1))
  if g('published')[:7]<sys.argv[1]: continue
  print(g('id')[-13:],g('published')[:10],g('title')[:140],'|',re.search('<name>(.*?)</name>',e).group(1))
  if len(sys.argv)>2: print('   ',g('summary'))
