from pathlib import Path
import json, csv, hashlib, collections, ctypes, sys, zipfile
from datetime import datetime, timezone
p=Path.cwd()
base=p.parent/'B_共同E0'
nr=p/'Native'
load=lambda f:json.loads(Path(f).read_text('utf-8-sig'))
def dump(f,d): Path(f).write_text(json.dumps(d,ensure_ascii=False,indent=2),'utf8')
def h(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest().upper()
def write_csv(f,rows):
    with open(f,'w',encoding='utf-8-sig',newline='') as out:
        wr=csv.DictWriter(out,fieldnames=list(dict.fromkeys(k for line in rows for k in line)))
        wr.writeheader()
        for line in rows:
            wr.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in line.items()})
m=load('C_逐配置数学回测目标.json')
cfgs=[name for name in m if name!='E0']
def count_ledger():
    l=[json.loads(s) for s in Path('C_流水.jsonl').read_text('utf-8-sig').splitlines() if s.strip()]
    return l,[d for d in l if d['event']=='reserve']
def publish():
    cfglist=load('C_主装配配置名.json'); assert set(cfglist)==set(m)|{'E0'},cfglist
    deps=load('C_主装配原生引用.json'); dep_paths=[Path(v) for v in deps[1::2]]
    assert all(d.is_file() and d.resolve().is_relative_to(nr.resolve()) for d in dep_paths),[str(d) for d in dep_paths if not d.is_file() or not d.resolve().is_relative_to(nr.resolve())]
    fs=sorted(f for f in nr.rglob('*') if f.suffix.lower() in ('.sldasm','.sldprt') and not f.name.startswith('~'))
    for f in fs:
        if f.suffix.lower()=='.sldprt' or f.name=='Paraxis_O7P7_N16_W0.SLDASM':
            assert h(f)==h(base/'Native'/f.relative_to(nr)),f
    native=[{'file':str(f.relative_to(p)).replace(chr(92),'/'),'bytes':f.stat().st_size,'sha256':h(f)} for f in fs]
    dump('C_原生依赖及指纹.json',{'files':native,'native_master_reported_dependency_count':len(dep_paths),'configs':cfglist})
    log,res=count_ledger()
    summ=[];axes=[];materials=[];pairs=[];metrics=[];wheel=[]
    for k in cfgs:
        d=load('C_判定_'+k+'.json');sr=d['source'];rows=d['rows']; gaps=load('C_白名单_'+k+'.json')
        reserve=[v for v in res if v.get('key')==k]
        raw=load('C_逐实例实测_'+k+'.json')
        count=len(raw); assert count==113 and len(gaps)==36
        allposes={x['name']:x for x in raw.values()}
        for r in rows:
            item=dict(config=k,source=sr,**{i:v for i,v in r.items() if i!='key'})
            metrics.append(item)
            if r.get('type')=='active':axes.append(item)
            if '实际最低点' in r['item'] or '胎面最低点' in r['item']:materials.append(item)
        for row in gaps:
            pairs.append(dict(config=k,**row))
        for side in ['L','R']:
            w=m[k]['sides'][side]['wheels']['aux_wheel']
            wheel.append(dict(config=k,side=side,source_key=sr,physical_instance=raw[side+'.aux_wheel']['name'],native_matrix=raw[side+'.aux_wheel']['T'],math_reference=w,contact_role=d['physical_contact_role']))
        summ.append(dict(config=k,source=sr,contact_role=d['physical_contact_role'],instances=count,checks=len(rows),passed=sum(r['status']=='通过' for r in rows),checks_pending_or_failed=sum(r['status']!='通过' for r in rows),
            native_pair_measurements=sum('distance_mm' in r for r in gaps),pair_slots_pending=sum('distance_mm' not in r for r in gaps),kernel=sum(v.get('kernel',0) for v in reserve),pairs=sum(v.get('pair',0) for v in reserve),retries=sum(v.get('retry',0) for v in reserve)))
    for name,lines in [('C_十配置汇总.csv',summ),('C_十配置完整误差表.csv',metrics),('C_十二轴实测.csv',axes),('C_接地材料点及间隙.csv',materials),('C_白名单汇总.csv',pairs),('C_W0双侧接口逐配置.csv',wheel)]:write_csv(name,lines)
    statuses=collections.Counter(x.get('category',x.get('status')) for x in pairs)
    exceptions=[{k:x.get(k) for k in ['config','slot','a','b','category','distance_mm']} for x in pairs if 'distance_mm' in x and x['distance_mm']<.000001 and x.get('category')!='design contact']
    dump('C_几何近零及工程缺口.json',{'slot_summary':dict(statuses),'non_design_near_zero':exceptions,'missing_ears':sorted(set(x['b'] for x in pairs if 'distance_mm' not in x)),'historical_proxy_bridge_CPE_lower_mm':-0.343750})
    active_unmatched=[(r['config'],r['item'],r['error']) for r in axes if r['status']!='通过']
    q=[r for r in metrics if r['config']=='Q1_K012' and r['unit']=='rad']
    print(json.dumps({'summary':summ,'pair_categories':dict(statuses),'non_design_near_zero':exceptions,'active_unmatched':active_unmatched,'Q1':q,'native_files':len(fs),'native_paths_in_master':len(dep_paths)},ensure_ascii=False))
if __name__=='__main__':publish()