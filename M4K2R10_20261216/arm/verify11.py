from base11 import *
from math import pi,sqrt
from numpy.polynomial import Polynomial as P
def rows(k,n):
 a=list(csv.DictReader(open(k+'.csv',encoding='utf-8-sig')))
 assert len(a)==n
 return a
S=json.loads(read('sections.json'))
err=[]
for row in rows('arm11',288):
 s=S[row['i']];chunks=next(t for t in s['cuts']if t['x']==float(row['x']))['section']
 v=np.array([float(row[k])for k in ['sa','sb','sc']]);a=np.zeros(3)
 for j,item in enumerate(chunks,1):
  b=np.array(item['mat'])@v*(.7 if str(j)==row['weak']else 1.)
  a+=b;err.append(abs(float(row[['','Npos','Nneg'][j]])-b[0]))
 err.append(max(abs(a-[float(row[k])for k in ['net','YZ','ZZ']])))
print('arm',max(err));assert max(err)<1e-6
print('face',sum(int(t['count'])for t in rows('face11',24)),sum(int(t['fail'])for t in rows('face11',24)))
print('sections',sum(int(t['count'])for t in rows('arm11',288)))
print('pin',sum(int(t['n'])for t in rows('pin11',120)))
diff=[];res=[]
for a in rows('pinCheck',360):
 t={k:float(v)for k,v in a.items()if k not in ['name','metric','slope','group']}
 r=t['r'];s=dict(flat=(0,0),inside=(1,-1),outside=(-1,1),left=(-1,-1),right=(1,1))[a['slope']]
 res.extend([abs(t['sh1']+t['sh2']+t['X1']+t['X2']-t['sign']*abs(t['axial'])),abs((t['dog']-t['dog2'])*t['side']*(sqrt(65)+sqrt(14.25))/2+r*(t['Y2']-t['Y1'])-t['torsion'])])
 if a['metric']!='upper':continue
 w=5.156
 l,u=-2.582+w*s[0]/6,2.582+w*s[1]/6
 V=[P([0.,0.]),P([0.,0.])]
 B=[]
 for k in 'XY':
  f,g=t[k+'1'],t[k+'2'];left=-((r+u)*f-(r-u)*g)/(u-l);right=-f-g-left
  B.append((f,left,right))
 mx=0
 for i in [0,1]:
  m=P([0.])
  for f,left,right in B:
   A,U=(f*(r-5.16),f)if i==0 else(f*(r+.004)+left*(.004-l),f+left)
   v=left if not i else right
   m+=P([A,w*U,w*v*(1-s[i])/2,w*v*s[i]/3])**2
  x=[0.,1.]+[t.real for t in m.deriv().roots()if abs(t.imag)<1e-8 and 0<t.real<1]
  mx=max(mx,max(m(v)for v in x))
 diff.append(t['peak']-sqrt(mx)*32/(pi*27))
print('pin residual',max(res),'bend bound excess',min(diff),max(diff))
assert max(res)<1.1e-6 and min(diff)>-1e-7

