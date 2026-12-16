from datum import *
for name,(n,s) in json.loads((d5/'sources.json').read_text(encoding='utf8')).items():
 p=Path(name);assert p.stat().st_size==n and hashlib.sha256(p.read_bytes()).hexdigest().upper()==s
for u,k,n in [('','K05',431),('combo_','K05_frame',513),('direct_','K05D',503),('DU_','K05DU',503)]:
 x=readcsv(u+'pairs.csv');q=readcsv(u+k+'_parts.csv');r=readcsv(u+k+'_compare.csv')
 assert len(x)==n and len(q)==len(r)==(116 if u else 88) and max(float(v['volume'])for v in x)<1e-6 and max(abs(float(v['delta']))for v in r)<.01
 print(k,len(q),n,sum(float(v['grams']) for v in q),max(abs(float(v['delta'])) for v in r))
for k,n in [('K05_fit',22308),('directfit',4268),('framefit',4268)]:
 a=readcsv(k+'.csv');assert len(a)==n and min(float(x['d']) for x in a)>0
 print(k,len(a),min(float(x['d'])for x in a))
for k,n in [('loads5',1408),('plate/loads',4224),('DP',576),('K05T',8448),('directload',2816),('full',138),('die4',32)]:
 assert len(readcsv(k+'.csv'))==n
for x in ['render','drender']:assert '66 renders OK' in Path(x+'.log').read_text()
print('complete')

