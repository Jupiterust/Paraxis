from pathlib import Path
import hashlib
s=Path('../publish_m6m1r2.py').read_text('utf-8-sig').replace('M6M1R2','M6M1Freeze').replace('m6m1r2','m6m1freeze').replace('m6lr2-20261220','m6m1r2-20261220')
kb=Path('E:/Paraxis/Paraxis_KB')
def line(prefix,new):
 global s
 old,=[x for x in s.splitlines() if x.startswith(prefix)]
 s=s.replace(old,new)
line('assert [sha(b)',"assert [sha(b)for b in before.values()]=="+repr([hashlib.sha256((kb/k).read_bytes()).hexdigest().upper()for k in ['CURRENT_STATE.md','index/events.jsonl','index/evidence.jsonl','index/authorizations.jsonl']]))
line("assert set('outputs","assert set('REPORT.md JP.md gate.py check_sources.py inputs.csv'.split())<=set(payload)")
line('scope=',"scope='M6-M1 阶段冻结及样机验证登记'")
line('msg=',"msg='JP 阶段冻结 M6-M1。15∶1 仍为基准，17∶1 保留 JU04＋L0 和 U504＋T0，V01～V06 待实测。M5-F59 仍暂停，建议 M5-F60 修复单足出口与右足接载，未获执行授权。'")
line('event=',"event=dict(event_id='event:'+tag,previous=prior,time=stamp.isoformat(timespec='seconds'),kind='stage_freeze',status='frozen_pending_prototype',scope=scope,sources=[auth,pause,*[pref+k for k in keys]],result=msg,meter=dict(inputs=len(inp),prototype_items=6,measured=0,math_added=0,lp=0,robot_root=0))")
s=s.replace('assert len(orig)==49','assert len(orig)==28').replace('../{target.name}/outputs/M6M1Freeze_20261220','../M6M1R2_20261220/outputs/M6M1R2_20261220').replace('[独立审核]','[样机验证清单]').replace("type='engineering_scope'","type='freeze_decision'")
with Path('../publish_m6m1freeze.py').open('x',encoding='utf8')as f:f.write(s)
g=Path('E:/Paraxis/M6LR2_20261220/gate.py').read_text('utf-8-sig').split('ns={')[0]
g=g[:g.index(" assert all(k in signed")]+""" assert signed=={'inputs.csv','REPORT.md','JP.md','gate.py','check_sources.py','prepare.py'}
assert len(rows('inputs.csv'))==28
assert all('V0'+str(i) in (p/'REPORT.md').read_text('utf-8-sig') for i in range(1,7))
print('freeze PASS',len(signed))
"""
Path('gate.py').write_text(g,encoding='utf8')
