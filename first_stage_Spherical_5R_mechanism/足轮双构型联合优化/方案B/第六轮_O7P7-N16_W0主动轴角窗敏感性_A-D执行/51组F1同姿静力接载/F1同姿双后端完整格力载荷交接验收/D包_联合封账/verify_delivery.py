"""Usage: python verify_delivery.py path-to-review.zip [published_sha256]. Standard library only."""
import hashlib,json,sys,zipfile
def check(ok,msg):
    if not ok:raise ValueError(msg)
def verify(path,h=None):
    if h:
        with open(path,'rb') as fd:check(hashlib.sha256(fd.read()).hexdigest().upper()==h.upper(),'whole ZIP hash')
    with zipfile.ZipFile(path) as z:
        check(z.testzip()==None,'CRC')
        files=z.namelist()
        check(len(files)==len(set(files)),'duplicate name')
        tab=json.loads(z.read('manifest.json'))
        check(set(files)==set(tab)|{'manifest.json'},'manifest')
        for n,m in tab.items():
            raw=z.read(n)
            check(m['bytes']==len(raw) and m['sha256']==hashlib.sha256(raw).hexdigest().upper(),n)
        base='D包_联合封账/'
        frozen=json.loads(z.read(base+'联合证据索引.json'))
        routes=json.loads(z.read(base+'归档路径映射.json'))
        check(routes.keys()==frozen.keys(),'index')
        for f,n in routes.items():
            check(tab[n]==frozen[f]['actual'],n)
        filesD=json.loads(z.read(base+'D包交付指纹.json'))
        for f,v in filesD.items():check(tab[base+f]==v,f)
        for pkg in 'ABC':
            p=next(t for t in tab if t.endswith('/'+pkg+'包交付指纹.json') and t.startswith(pkg+'包_'))
            for fn,m in json.loads(z.read(p)).items():
                check(tab[p.rsplit('/',1)[0]+'/'+fn]==m,fn)
        print('Verified',len(tab),'entries and',len(frozen),'source links. Hashes only, no physical calculations.')
if __name__=='__main__':verify(*sys.argv[1:])
