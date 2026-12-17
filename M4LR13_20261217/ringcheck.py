from joint12 import *
from scipy.integrate import quad
rows=[]
for v in table('annular'):
 R=5.5;r=(11-5*np.sqrt(3)*.5/8)/2
 x=float(v['cut']);p=float(v['minPeak3'])
 def integrate(n):
  def strip(t):return 2*t**n*(np.sqrt(max(0,R**2-t**2))-np.sqrt(max(0,r**2-t**2)))
  return 3*p*quad(strip,x,R,points=[-r,r],epsabs=1e-12,epsrel=1e-11)[0]
 err=abs(integrate(0)-float(v['P']));dm=abs(integrate(1)-float(v['M']))
 assert max(err,dm)<1e-5 and float(v['mean'])<=p+1e-9,(err,dm)
 rows.append(dict(i=len(rows),Perr=err,Merr=dm))
write('ringcheck',rows)
print(len(rows),max(a['Perr']for a in rows),max(a['Merr']for a in rows))

