from merge import *
def hybrid():
 d=elements('H')
 for k,v in stations2('C').items():
  if k[-1] in '12': d[k]=v
 d.update(washer());return d
if __name__=='__main__':
 d=hybrid()
 out10('massMW.csv',table(d))
 verify(d,'M')
 d.update(create());d.update(kit())
 verify(d,'M_E0')
 for tag in 'HC':
  f=elements(tag);f.update(washer());out10('mass'+tag+'W.csv',table(f))
