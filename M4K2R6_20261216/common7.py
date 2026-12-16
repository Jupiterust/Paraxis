from merge6 import *
from pathlib import Path
here=Path(__file__).resolve().parent
k6=Path('E:/Paraxis/M4K2R5_20261216')
def save7(path,data):
 with (here/path).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def base7():
 return dict(zip([r['key'] for r in readcsv(k6/'K06_parts.csv')],get(k6/'K06.step'),strict=True))
if __name__=='__main__':
 check(k6/'SHA256.txt','81C3FC1310F979E54D5DC6AB50453F3219CCCF2AE291D609A491B0BB4672ECBC')
 assert h6(k6/'K06_review.zip')=='BAFB5FDEAAE2742B4D379161677E0A13EF0CF96B35D84A379B1AEC22AA42800A'
 b=json.loads((k6/'sources.json').read_bytes())
 for p,v in b.items():assert h6(Path(p))==v[1]
 (here/'sources.json').write_bytes((k6/'sources.json').read_bytes())
 print('checked',len((k6/'SHA256.txt').read_text().splitlines()),len(b))
 for j in 'CD':
  for i in [2,3]:
   T=np.linalg.inv(flat(j))@seat(j,i)
   print(j,i,np.round([(T@np.r_[p,1])[[0,2]] for p in boltgroup()],4))
