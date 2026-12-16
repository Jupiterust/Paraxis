from load7 import *
from pathlib import Path
base=Path(__file__).resolve().parent
k7=Path('E:/Paraxis/M4K2R6_20261216')
def save8(path,data):
 with (base/path).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def base8():
 return dict(zip([r['key'] for r in readcsv(k7/'K07_parts.csv')],get(k7/'K07.step'),strict=True))
if __name__=='__main__':
 check(k7/'SHA256.txt','9D2F601F21193283507340A704C7AEC177B7902D6E3DE2D2F05045441EB75C75')
 assert h6(k7/'K07_review.zip')=='48E05BBCEB03F5C550F07D8A0E334CC059C1773317E3C88BAA5572E25EF7C715'
 b=json.loads((k7/'sources.json').read_bytes())
 for p,v in b.items():assert h6(Path(p))==v[1]
 (base/'sources.json').write_bytes((k7/'sources.json').read_bytes())
 print('checked',len((k7/'SHA256.txt').read_text().splitlines()),len(b))
 print([(float(x['R']),z['i']) for x,z in zip(oldR,ids) if x['group']=='foot'][:2])
 print('shell',g.box(get(k7/'light/P7A.step')[1]))

def parts8():
 p=get('mount/P8C.step');p[1]=get('shell8.step')[0];return p
