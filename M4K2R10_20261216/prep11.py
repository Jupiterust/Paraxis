from core10 import *
k=k9.parent/'M4K2R9_20261216'
if __name__=='__main__':
 check(k/'SHA256.txt','294A1DC3B993ED4E397FD576630A6D13F6B7C3D65E78ABA2C788897F425A2FC1')
 assert h6(k/'K10_review.zip')=='1B86ACDD41E21D936C42D67CFEAB61A25C2699668951A07E8A01E92A1E7C2DFA'
 for p,v in json.loads((k/'sources.json').read_bytes()).items():assert h6(Path(p))==v[1]
 Path('sources.json').write_bytes((k/'sources.json').read_bytes())
 print('K10 verified',len((k/'SHA256.txt').read_text().splitlines()))

