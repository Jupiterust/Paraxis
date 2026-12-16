from five import *
from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
old=d5
def h6(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
check(old/'SHA256.txt','C2A70D675AFD107D588B6E9332319A6EB6AAE946BD093671DAE645608246FE5A')
def save6(name,rows):
 with (root/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def stack6():
 return dict(zip([r['key'] for r in readcsv(old/'DU_K05DU_parts.csv')],get(old/'K05DU.step'),strict=True))
o6,R6,_=frame(ref,'L');H6=xf(R6,o6);I6=np.linalg.inv(H6)
def at6(t,s,k):
 if k[0] in 'RF':return ms(t,s,int(k[1]),phase[int(k[1])])
 return transforms(t,s,[k])[k]
def savepart(v,n):
 w=g.STEPControl_Writer();assert int(w.Transfer(v,g.STEPControl_AsIs))==1 and int(w.Write(n))==1
 arr=get(n);assert abs(sum(vol(x) for x in arr)-vol(v))<.01
 assert all(valid(x)[:2]==(1,True) for x in arr)
 return arr
def common6(x,y):
 c=g.BRepAlgoAPI_Common(x,y);assert c.IsDone()
 return sum(abs(vol(v)) for v in g.walk(c.Shape(),g.TopAbs_SOLID))
if __name__=='__main__':
 data=json.loads((old/'sources.json').read_bytes())
 assert all(h6(Path(s))==v[1]for s,v in data.items())
 assert h6(old/'K05_review.zip')=='5BCCF2FF9305AA39D1493BB378A4FD2BB718BAA454F7D2DFF3CF8D23AA9D65D9'
 (root/'sources.json').write_bytes((old/'sources.json').read_bytes())
 print('source files',len(data),'K05',len((old/'SHA256.txt').read_text().splitlines()))
 print('motor',[(j,i,np.round(np.linalg.inv(flat(j))@seat(j,i),3)) for j in 'CD' for i in (2,3)])
 print('K',K,'P',P,'prev',prev,'g',g.__file__)
