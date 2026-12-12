
import sys,json,re,hashlib
from pathlib import Path
r=Path(sys.argv[1]); o=Path(sys.argv[2])
tr=[Path(p) for p in json.loads((o/'A0_实际依赖跟踪_原始路径.json').read_text(encoding='utf-8-sig'))]
app=json.loads((o/'A0_签批附录34项指纹.json').read_text(encoding='utf8'))['appendix']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def j(p):return json.loads(p.read_text(encoding='utf-8-sig'))
tr+=list(map(Path,j(o/'A0_原件实际读取路径与执行函数.json')['paths']))
tr=list(dict.fromkeys(tr))
reg={}
dreg=set()
# Pin the oldest source manifests used to cross-reference paths, plus later
# immutable seals where an older run did not include an imported helper.
q=[Path(x['path']) for x in app if x['id'] in ('16','23','34')]
q+=list(r.glob('*/专项交付_SHA256.json'))+list(r.glob('*/结项文件_SHA256.json'))
q+=list(r.glob('*/执行登记与输入指纹.json'))+list(r.glob('*/证据与输入_SHA256.json'))
q+=list(r.glob('*/*输入及签批指纹.json'))+list(r.glob('*/*输入指纹.json'))
q+=list(r.glob('*/*输入版本与执行前指纹.json'))+list(r.glob('*/*完整回放执行指纹.json'))
q+=list(r.glob('*/*执行后输入指纹核对.json'))+list(r.glob('*/*源文件执行后指纹核对.json'))
for x in app:
 reg.setdefault(Path(x['path']),[]).append(('批准附录'+x['id'],x['expected']))
def parse(obj,source):
 if isinstance(obj,dict):
  for k,v in obj.items():
   if isinstance(k,str) and (isinstance(v,str) and re.fullmatch(r'[a-fA-F0-9]{64}',v) or isinstance(v,dict) and
           isinstance(v.get('sha256'),str) and re.fullmatch(r'[a-fA-F0-9]{64}',v['sha256'])):
    path=Path(k)
    if not path.is_absolute():path=source.parent/path
    reg.setdefault(path.resolve(),[]).append((str(source), (v if isinstance(v,str) else v['sha256']).upper()))
   elif isinstance(v,(list,dict)):
    parse(v,source)
 elif isinstance(obj,list):
  for x in obj:parse(x,source)
q+=list(r.rglob('*SHA256*.json'))+list(r.rglob('*指纹*.json'))
for p in dict.fromkeys(q):
 try: parse(j(p),p)
 except (ValueError,OSError):continue
out=[]
for p in tr:
 if p.is_relative_to(o) or p.suffix=='.pyc':continue
 got=sha(p)
 valid=reg.get(p,[])
 # An equal SHA-256 for an exact path is used as corroboration. Record all candidates.
 out.append(dict(path=str(p),fingerprint=got,versions=[dict(source=z,digest=s) for z,s in valid],
  match=any(got==s for z,s in valid)))
for x in out:
 if not x['match']:print(('mismatch' if x['versions'] else 'unregistered'),x['path'],len(x['versions']))
print('actual',len(out),'matched',sum(x['match'] for x in out))
(o/'A0_传递依赖指纹预审.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf8')

