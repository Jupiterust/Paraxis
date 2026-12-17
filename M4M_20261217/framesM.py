from sources import *
def U(a):return a/np.linalg.norm(a)
def cp(t,s):
 X=lambda k:t[s+'.'+k][9:12]*1000
 c=X('C');x=U(X('P')-c);z=U(np.cross(X('P')-X('DP'),x))
 return xf(np.column_stack((x,np.cross(z,x),z)),c)
def localM(t,s):
 return {k[2:]:np.linalg.inv(cp(t,s))@g.matrix([0,0]+list(v)) for k,v in t.items()if k.startswith(s+'.')}
def rows(s):return list(csv.reader(open(root/('M4I2_20261216/r_F0_'+s+'.tsv')),delimiter='\t'))
ix=[i for i in range(106) if i not in (1,28,29,30,33,34,97,9,0,2,3,4,5,6,10,11)]
def ori(s):return {i:g.matrix(rows(s)[n])for i,n in enumerate(ix)}
if __name__=='__main__':
 for s in 'LR':
  a=ori(s)
  for i in ([0,18,19,26,27,32,41,42,82,84]if s=='L'else[26,27,41]):print(i,rows(s)[ix[i]][1],np.round(a[i][:3].ravel(),3))
  t=localM(scenes['II_L_080'],s)
  for k in ('footplate','carrier','N1_rod','N1_crank','N1_Upin','N1_Vpin','Pitch_axis','Roll_axis','wheel','aux_wheel','N1_case'):
   print(k,np.round(t[k][:3].ravel(),3))

