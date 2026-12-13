"""Offline byte verification only. python -I -B check_zip.py ARCHIVE.zip"""
import csv, hashlib, io, sys, zipfile
def require(ok,message):
    if not ok:
        raise ValueError(message)
def digest(data):
    return hashlib.sha256(data).hexdigest().upper()
def verify(path):
    with zipfile.ZipFile(path) as z:
        names=z.namelist()
        require(len(names)==len(set(names)), 'duplicate member')
        require(all(not n.startswith(('/', '\\')) and '..' not in n.split('/') and ':' not in n and '\\' not in n for n in names),'invalid name')
        def rows(name):
            return list(csv.reader(io.StringIO(z.read(name).decode('utf-8-sig'))))[1:]
        manifest='包内成员指纹.csv'
        items=rows(manifest)
        require(len(items)==len(names)-1 and {i[0] for i in items}==set(names)-{manifest},'coverage')
        def check(n,size,h):
            b=z.read(n)
            require(len(b)==int(size) and digest(b)==h,n)
        for row in items+rows('规范附件指纹.csv'):
            check(*row[:3])
        refs=rows('输入依赖及SHA256清单.csv')
        omitted=[]
        for r in refs:
            if r[-1].startswith('sources/'):
                check(r[-1],r[5],r[6])
            else:
                omitted.append(r[0])
        require(omitted==['B-B共同E0接口缓存','REST05','REST07'],str(omitted))
        doc=next(n for n in names if '正式执行任务书_v1.0_待三方联合审核.md' in n and '/' not in n)
        require(digest(z.read('规范附件指纹.csv')) in z.read(doc).decode(),'normative hash')
        print('verified',len(items),'payloads',len(refs),'reference rows','omitted',omitted)
        print(doc,len(z.read(doc)),digest(z.read(doc)))
        print('manifest',digest(z.read(manifest)))
if __name__=='__main__':
    verify(sys.argv[1])
