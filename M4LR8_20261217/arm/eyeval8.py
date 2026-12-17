from stress8 import *
def eye():
 r=records('../eyesP.csv');f=np.load('eyePC2_2.4.npz');h=np.load('PC2_2.4.npz')['H']
 e=eigvalsh(f['H'],h);C=f['C'];M=f['M'];V=f['V'];rows=[]
 for tag in ['PN','PS','PF','PE','P_smallSoft']:
  sel=[v for v in r if v['tag']==tag and v['part']=='C2']
  if not sel:continue
  ff=np.array([[float(v[k])for k in ['Fx','Fy','Fz','Mx','My','Mz']] for v in sel])
  assert ff.shape==(208,6)
  a,b,c,d,e0,g=(M@ff.T).transpose(1,0,2)
  s=np.sqrt(.5*((a-b)**2+(b-c)**2+(c-a)**2)+3*(d*d+e0*e0+g*g))
  i,j=np.unravel_index(s.argmax(),s.shape)
  row=dict(tag=tag,n=len(V),dof=f['ndof'],V=V.sum(),err=f['res'],err2=f['res2'],meshmin=e.min(),meshmax=e.max(),eye=s[C[:,1]<17].max(),fork=s[C[:,1]>44].max(),peak=s.max(),x=C[i,0],y=C[i,1],z=C[i,2],motor=sel[j]['motor'],ix=sel[j]['ix'],mirror=sel[j]['mirror'])
  rows.append(row);print(tag,row['peak'],row['eye'],row['fork'])
 write('eye.csv',rows)
if __name__=='__main__':eye()
