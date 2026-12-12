from meter import *
root=BASE.parent
stamp=read('A_签批与直接原件.json')
cache=dict(stamp['files'])
def fname(suffix):
    res=[(k,v) for k,v in cache.items() if k.endswith('/'+suffix) or k==suffix]
    assert len(res)==1,(suffix,len(res));return Path(res[0][1]['path'])
def fn(suffix):
    return fname(suffix).resolve()
def sealed(p,why,expected=None,size=None):
    p=Path(p).resolve();body=p.read_bytes();h=hashlib.sha256(body).hexdigest().upper()
    if expected is not None:assert h==expected.upper(),(str(p),expected,h)
    if size is not None:assert size==len(body),(str(p),size,len(body))
    label=str(p.relative_to(root)) if p.is_relative_to(root) else str(p)
    label=label.replace('\\','/')
    old=cache.get(label)
    if old is not None:
        assert (old['sha256'],old['size'])==(h,len(body)),label
    else:
        cache[label]=dict(path=str(p),size=len(body),sha256=h,expected=expected,role=why)
        log('source_register',path=str(p),bytes=len(body),sha256=h,purpose=why,expected=expected)
    return body
def j(suffix):
    p=fn(suffix)
    return read(p)  # Direct digests were checked in A and rechecked before geometry.
