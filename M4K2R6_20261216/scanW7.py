from kscan7 import *
if __name__=='__main__':
 a=view6()
 p=g.compound(get('light/P7W.step'))
 for n in '1234':a['M'+n+'_2']=p
 check4(pack(a),'K07W')
