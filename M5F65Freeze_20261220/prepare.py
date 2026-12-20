from check_sources import *
kb=root/'Paraxis_KB'
files=[kb/x for x in ['CURRENT_STATE.md','index/events.jsonl','index/evidence.jsonl','index/authorizations.jsonl']]
state=[sha(p.read_bytes())for p in files]
ev=json.loads(files[1].read_bytes().strip().splitlines()[-1])
assert ev['event_id']=='event:m5f65-20261220'
records=[json.loads(line)for line in files[2].read_bytes().splitlines()if b'"evidence:m5f65-20261220-'in line]
assert len(records)==25
with (b/'inputs.csv').open('x',newline='',encoding='utf-8-sig')as f:
 w=csv.writer(f);w.writerow(['relative','original','bytes','sha256'])
 for r in records:
  assert r['id']in ev['sources']
  w.writerow([r['relative_path'],root/r['relative_path'],r['bytes'],r['sha256'].upper()])
check()
s=(b.parent/'publish_m6m1freeze.py').read_text('utf-8-sig').replace('M6M1Freeze','M5F65Freeze').replace('m6m1freeze','m5f65freeze').replace('m6m1r2','m5f65').replace('==28','==25')
s=s.replace('M6-M1 阶段冻结及样机验证登记','M5-F65 阶段性归档与 M5-F66 暂缓登记').replace('frozen_pending_prototype','archived_f66_deferred').replace('prototype_items=6,measured=0','reserved=0,engineering_added=0').replace('stage_freeze','stage_archive').replace('freeze_decision','archive_decision')
def swap(a,z):
 global s
 assert sum(x.startswith(a)for x in s.splitlines())==1
 s='\n'.join(z if x.startswith(a) else x for x in s.splitlines())+'\n'
swap('assert [sha(b)','assert [sha(b)for b in before.values()]=='+repr(state))
swap('msg=',"msg='JP 同意 M5-F65 阶段性归档，暂缓启动 M5-F66。保留前序局部见证、未决事项和全部失败记录。下一方向为「Paraxis N16足踝执行器需求重构、低成本传动与十二轴动力资源联合优化专项」，等待 JP 安排，尚未启动或预占额度。'")
swap('截至 event:',"截至 event:{tag}。[归档裁定](../{target.name}/REPORT.md) · [F65 审核报告](../M5F65_20261220/REPORT.md) · [归档包](../{target.name}/{zipname})")
assert 'M6M1'not in s
with (b.parent/'publish_m5f65freeze.py').open('x',encoding='utf8')as f:f.write(s)
