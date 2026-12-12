from meter import *
import re,io,csv
src=BASE.parent/'第六轮_任务书待联合审核'
task=src/'Paraxis_O7P7-N16_W0整机姿态窗口与接触顺序_双向足轮切换路径联合重构_A-D正式执行任务书_v1.0_待三方签批.md'
authorization=src/'Paraxis_W0双向足轮切换_A-D_v1.0_三方签批与JP原始执行授权登记.md'
registry={}
def freeze(p,why,expected=None):
    p=p.resolve();bb=p.read_bytes()
    h=hashlib.sha256(bb).hexdigest().upper()
    if expected is not None:assert (len(bb),h)==expected,p
    id=str(p.relative_to(BASE.parent)).replace('\\','/')
    registry[id]=dict(path=str(p),size=len(bb),sha256=h,
                   expected=None if expected is None else expected[1],role=why)
    log('source_register',path=str(p),purpose=why,bytes=len(bb),sha256=h)
    return bb
with reserve('read','签批、原37件和研究材料预登记'):
    preflight=read('A0_空数据计量验收.json')
    assert preflight['pass_'] and preflight['descendant_dead']
    failed=BASE/'supervise.py.首次故障原件'
    assert digest(failed)=='2A1A4D422AA6A79E459B291F74DBC7B1DD76CA4C81FA67155A887E8F5846DA6D'
    hist=rows()
    first=next(r for r in hist if r['event']=='pack_end')
    assert first['duration_ns']==153454700 and first['exit_code']==1
    tasktext=freeze(task,'签批执行稿',(36075,TASK_SHA)).decode('utf-8-sig')
    appro=freeze(authorization,'原签批关联').decode('utf-8-sig')
    assert TASK_SHA in appro and all(x in appro for x in ('JP','Agent 1','Agent 2','我也同意'))
    links=re.findall(r'^\| \[[^\]]+\]\(<([^>]+)>\) \| [^|]+ \| (\d+) \| [\x60]([A-F0-9]{64})[\x60] \|$',tasktext,re.M)
    assert len(links)==37
    paths={}
    for j,(p,n,h) in enumerate(links,1):
        fn=(src/p).resolve()
        freeze(fn,f'签批附录 {j}',(int(n),h))
        paths[fn.name]=str(fn)
    print(appro[:6000])
    write('A_签批与直接原件.json',dict(task_sha=TASK_SHA,approval=str(authorization),files=registry,paths=paths,
        first_failed_s=.1534547,fixed_sha=digest(BASE/'supervise.py'),
        failure_archive_sha=digest(failed),current_recovery='JP同意按原预算恢复，先重做空数据，再读源。'))
with reserve('read','Q1与F0归档字段核对'):
    def rd(k):return json.loads(Path(paths[k]).read_text('utf-8-sig'))
    for label,x in [
       ('Q1 geom',rd('B_唯一端点四项改善与滚动.json')),('Q1 main',rd('C_唯一端点主配载.json')),('Q1 ind',rd('D_独立配载.json')),
       ('W0 matrix',rd('B_W0_物理矩阵.json')),('shared E0',rd('A_C_000.json')),
       ('reference track',rd('A_签批回归与路线冻结.json')),('phase III rough',rd('BC_首选两向粗扫_零偏差.json'))]:
        print(label,list(x) if isinstance(x,dict) else list(x[0]))
        if label=='Q1 geom':
            print('proof guard',x['proof'].get('source_error_material'), x['proof'].get('position_input_guard_m'))
    pkey=next(k for k,v in registry.items() if k.endswith('同帧见证/C_L_080_初筛_x.json'))
    fi=json.loads(Path(registry[pkey]['path']).read_text('utf-8-sig'))
    print('F geometry', list(fi['geometry']),fi['lowest_m'],fi['geometry']['foot_xy_m'],'p',fi['x_world_m_rad'])
    for field in ('result','extra','wrench_points','contact'):
        v=fi[field];print('F',field,list(v) if isinstance(v,dict) else str(v)[:200])
    for k in ['phase3.py','phase3_route.py']:
        tt=Path(paths[k]).read_text('utf-8-sig').splitlines()
        print(k,[(i+1,l) for i,l in enumerate(tt) if l.startswith('def ')][:28])
