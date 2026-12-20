from physics import *
s=Path('neighbors.py').read_text('utf-8-sig')
for m,label in [(39,'J'),(26,'K')]:
 y=s.replace('18,19,21,22','28,29,31,32'if m==39 else '18,19').replace('i/26','i/'+str(m)).replace('get(26,n','get('+str(m)+',n').replace("f'H/","f'I/"if m==39 else "f'D03/").replace("'N_","'"+label+"_")
 exec(y)
