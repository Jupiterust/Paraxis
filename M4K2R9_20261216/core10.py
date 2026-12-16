from core9 import *
k9=k8.parent/'M4K2R8_20261216'
def out10(k,r):
 with Path(k).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
if __name__=='__main__':
 check(k9/'SHA256.txt','A4F462E9C69D17393D5CB780D956AAC2484B726EB7F479E7B758A0683CDDA58B')
 assert h6(k9/'K09_review.zip')=='39D5CE738E022F4B5570BABB38E0E89246A697463770B0DB77B4DB7587523D2A'
 inputs=json.loads((k9/'sources.json').read_bytes())
 for p,v in inputs.items():assert h6(Path(p))==v[1]
 Path('sources.json').write_bytes((k9/'sources.json').read_bytes())
 print('verified K09',len((k9/'SHA256.txt').read_text().splitlines()),len(inputs))
 for k in ['K09_parts.csv','K09.step','K09_arms.step']:
  Path(k).write_bytes((k9/k).read_bytes())
 for name in ['merge9','integral9','kscan9','scan9','viewer9','detail9','body9']:
  s=(k9/(name+'.py')).read_text(encoding='utf-8-sig').replace('from core9','from core10').replace('K09E','K10A').replace('out9','out10').replace('P9E.step','P10A.step').replace('merge9','merge10').replace('kscan9','kscan10').replace("k09e","k10a").replace('../K09','../K10').replace('前通孔、缩头前套与加大让位','六管局部让刀与后唇退让').replace('前套采用 Ø7.36 头，余壳径隙 0.20。','Ø3 刀具让位，余壳后唇退 0.63。主装仍用原拉件。')
  if name=='merge9':s=s.split("if __name__")[0]
  Path(name[:-1]+'10.py').write_text(s,encoding='utf8')

