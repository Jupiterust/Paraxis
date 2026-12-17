from n8 import *
rows=[]
for i in '23':
 a='C'+i
 w=get('N'+a+'.step')[0];l=get('LN'+a+'.step')[0]
 v=get(prev/'arm'/('A'+a+'.step'))[0];V,*c=precision(w);U,*u=precision(l)
 assert valid(w)[:2]==valid(l)[:2]==(1,True)
 assert abs(V-U)<1e-4
 save('test'+a,[l])
 T=precision(get('test'+a+'.step')[0])[0]
 rows.append(dict(id='LA'+a,local='N'+a+'.step',V=U,x=u[0],y=u[1],z=u[2],m_g=U*.0027,delta_g=(U-precision(v)[0])*.0027,deltaV=T-U))
out10('readback.csv',rows)

