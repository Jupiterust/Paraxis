"""Collect files at the D stopping point without invoking any model."""
from ledger import *
from verify_delivery import verify
import zipfile,io
def get(n):return json.loads((D/n).read_bytes())
def save(n,obj):
    with (D/n).open('x',encoding='utf8') as f:json.dump(obj,f,ensure_ascii=False,indent=1)
def build():
    ledger=list(map(json.loads,log.read_bytes().splitlines()))
    require(ledger[-1]['operation']=='archive_audit_done','reconcile first')
    require(ledger[-1]['summary_sha256']==digest(D/'联合封账结果.json') and ledger[-1]['index_sha256']==digest(D/'联合证据索引.json'),'audit hashes')
    files={};routes={};idx=get('联合证据索引.json')
    for i,(src,ref) in enumerate(idx.items()):
        p=Path(src);require(fp(p.read_bytes())==ref['actual'],p)
        name=p.relative_to(P).as_posix() if p.is_relative_to(P) else f'original/{i:03}_'+p.name
        require(name not in files,name)
        files[name]=p;routes[src]=name
    save('归档路径映射.json',routes)
    rep=next(D.glob('*联合封账报告.md'))
    event('D_closed_for_review',report=digest(rep),script=digest(Path(__file__)),axis_table=digest(D/'十二轴同单位对照.csv'),
          path_map=digest(D/'归档路径映射.json'),Agent1_acceptance=None,Agent2_acceptance=None,JP_final=None,remaining=11470)
    save('D包交付指纹.json',{p.name:fp(p.read_bytes()) for p in sorted(D.iterdir()) if p.is_file()})
    for p in D.iterdir():
        if p.is_file():files[p.relative_to(P).as_posix()]=p
    out=P/'F1_D包联合封账_三方独立审核资料_v1.0.zip'
    with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED) as z:
        manifest={}
        for n,p in files.items():
            data=p.read_bytes();z.writestr(n,data);manifest[n]=fp(data)
        z.writestr('manifest.json',json.dumps(manifest,ensure_ascii=False,indent=1))
    verify(out)
    print(fp(out.read_bytes()))
if __name__=='__main__':build()
