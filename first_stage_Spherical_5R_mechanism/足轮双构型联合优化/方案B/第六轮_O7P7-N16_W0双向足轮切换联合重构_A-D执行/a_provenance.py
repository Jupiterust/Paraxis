from meter import *
p=read('A_签批与直接原件.json')
root=BASE.parent
def one(gl):
 m=list(root.glob(gl));assert len(m)==1,(gl,m);return m[0]
def pick(label,f):
 data=read(f);ls=list(data)[:5];print(label,'type',type(data).__name__,'keys',ls)
 if isinstance(data,dict):
    print([(k,type(v).__name__,(list(v)[:4] if isinstance(v,dict) else (len(v) if isinstance(v,list) else v))) for k,v in data.items()][:16])
    for k,v in data.items():
        if isinstance(v,list) and v and isinstance(v[0],dict):print(k,str(v[0])[:370])
 elif data:print(str(data[0])[:420])
def register(f,role):
 h=digest(f)
 log('source_register',path=str(f.resolve()),bytes=f.stat().st_size,sha256=h,purpose=role)
 return dict(path=str(f.resolve()),size=f.stat().st_size,sha256=h,role=role)
with reserve('read','阶段 III 和 I 依赖清单与函数入口审计'):
    rs={}
    for g in ['第六轮_O7P7-N16整机800_450*/A0_输入指纹与前置调用账.json','第六轮_O7P7-N16整机800_450*/原件回验与实际依赖补充.json',
         '第六轮_O7P7-N16整机800_450*/交付_SHA256.json','第六轮_O7P7-N16十二轴整机与双侧卸载/A0_签批附录34项指纹.json',
         '第六轮_O7P7-N16十二轴整机与双侧卸载/交付_SHA256.json','第六轮_O7P7-N16单足支撑十二轴力矩可行域_阶段II/交付_SHA256.json']:
        f=one(g);rs[str(f)]=register(f,'上游批准和发布的依赖清单');pick(g,f)
    for g in ['第六轮_O7P7-N16十二轴整机与双侧卸载/n16_model.py','第六轮_O7P7-N16整机800_450*/phase3_a.py',
        '第六轮_O7P7-N16整机800_450*/phase3_cont.py']:
        f=one(g);rs[str(f)]=register(f,'上游只读公式审计')
        lines=f.read_text('utf8').splitlines();print(f.name,[(i+1,l) for i,l in enumerate(lines) if l.startswith('def ')])
        for i,l in enumerate(lines):
            if l.startswith(('def configuration','def state(','def prepare(','def verify_solution','def static_')):
                print('\n'.join(lines[i:i+33]))
    write('A_依赖清单及入口索引.json',rs)
