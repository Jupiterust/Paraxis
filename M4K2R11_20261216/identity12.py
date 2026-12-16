from pathlib import Path
import re,hashlib
def trace(name):
 data=Path(__file__).with_name('K12'+name+'_local.step').read_bytes().split(b'DATA;')[1]
 a=data.split(b'#85881 =')[0]
 assert b'#85880 = NEXT_ASSEMBLY_USAGE_OCCURRENCE' in a and a.count(b'NEXT_ASSEMBLY_USAGE_OCCURRENCE')==15
 assert b"#85878 = ITEM_DEFINED_TRANSFORMATION('','',#11,#71);" in a
 assert not re.search(rb'#(?:75|76|77|78)\b',a.split(b'#79 =')[1])
 a=re.sub(rb'#75 = .*?(?=#79 =)',b'',a,flags=re.S)
 a=re.sub(rb'Open CASCADE STEP translator 8.0 [12]',b'Common',a)
 a=re.sub(rb"NEXT_ASSEMBLY_USAGE_OCCURRENCE\('\d+'",b"NEXT_ASSEMBLY_USAGE_OCCURRENCE('n'",a)
 return a
a,b=map(trace,'SR')
assert a==b
print('same normalized STEP definitions 1-15 incl placements',len(a),hashlib.sha256(a).hexdigest())
