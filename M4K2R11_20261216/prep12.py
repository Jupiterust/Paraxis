from prep11 import *
u11=k9.parent/'M4K2R10_20261216'
def read11(n):return get(u11/'head'/(n+'.step'))
if __name__=='__main__':
 check(u11/'SHA256.txt','0845992C838ABE9560D2FFC8427A37A7D119ABD64A7182DF84673DF45D391FD9')
 assert h6(u11/'K11_review.zip')=='5878AA4B7EED6628983750B399F31F2AB4E180973751212AEC2162ADA01AEC4A'
 for p,v in json.loads((u11/'sources.json').read_bytes()).items():assert h6(Path(p))==v[1]
 Path('sources.json').write_bytes((u11/'sources.json').read_bytes())
 print('K11 verified',len((u11/'SHA256.txt').read_text().splitlines()))
 for j,v in enumerate(read11('Head11')):print(j,g.box(v),vol(v))

