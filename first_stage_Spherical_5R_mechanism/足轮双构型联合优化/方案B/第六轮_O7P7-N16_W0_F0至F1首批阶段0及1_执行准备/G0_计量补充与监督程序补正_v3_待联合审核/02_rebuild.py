"""Offline audit only. Extract ZIP then python -I -B 02_rebuild.py. No study imports."""
from pathlib import Path
from datetime import datetime,timedelta,timezone
import csv,hashlib,io,json,sys
def rebuild(v,create=False):
 d=v/'原件'
 def j(p):return json.loads(p.read_bytes())
 def write(name,rows):
  b=io.StringIO(newline='');csv.writer(b).writerows(rows)
  p=v/name;body=b.getvalue().encode('utf-8-sig')
  if create:
   with p.open('xb') as f:f.write(body)
  elif p.read_bytes()!=body:raise ValueError(name)
 def add(n,t,label,orig,kind='运行',note='事件采样，非写后',wall=''):
  events.append([n,t,label,orig,kind,note,wall])
 runs=['01/run01','02/run02','03/v1/debug01','03/v2/debug02','03/formal']
 events=[];lines={};cl=[];start=[];a1=j(d/'A1/checks.json')
 for n in runs:
  root=d/n;prev='0'*64;ls=[]
  for i,line in enumerate((root/'journal.jsonl').read_bytes().splitlines(True),1):
   e=json.loads(line)
   if e['seq']!=i or e['previous']!=prev or (ls and e['ns']<ls[-1]['ns']):raise ValueError((n,i))
   prev=hashlib.sha256(line).hexdigest()
   ls.append(e)
   source=f'{n}/journal.jsonl#{i}'
   if i==1:
    start.append(e['start']);add(n,e['start'],'单调钟起点',source+'.start','启钟','授权关联见首行或对应冻结件')
   label=e['event']+' '+e['scope']
   add(n,e['ns'],label,source+'.ns','清理' if e['event'] in ('tree_empty','termination_issued','census_before_check','handle_exit') else '调试' if 'debug' in n else '运行','同条墙钟早于或邻近事件采样' if i==1 else '写前采样',e.get('wall',''))
   if i>1 and 'start' in e:add(n,e['start'],'单元开始',source+'.start')
   for key in ['request_ns','api_return_ns','confirmed_ns','observed_ns']:
    if key in e:add(n,e[key],key,source+'.'+key,'清理','原字段')
   if e['event']=='tree_empty' and n=='02/run02':
    for rec in e['termination']:add(n,rec['request_ns'],'请求终止',source+'.termination','清理')
  if prev!=a1['chains'][root.name]['head']:raise ValueError(n)
  lines[n]=ls
  if '03/' in n:
   c=j(root/'close.json');assert c['final_hash']==prev
   cl.append(c['after_flush_ns']);add(n,cl[-1],'末行刷盘后',n+'/close.json.after_flush_ns','封账','早于 close 文件写毕')
 r1,r2,b,d2,f=start
 stop1=j(d/'01/run01/stop.json')['account']['ns']
 stop2=lines[runs[1]][-1]['ns']
 add(runs[0],stop1,'故障账快照','01/run01/stop.json.account.ns','停点','下界，未见尾部确认')
 r=j(next((d/'03/审核').glob('06*')));cut=r['review_cutoff_ns']
 assert j(d/'03/clock.json')['start']==r['clock_start_ns']==b and cl[-1]==r['after_formal_flush_ns']
 add('03',cut,'报告与打包后采样','03/审核/06.review_cutoff_ns','打包','不含该回执自身写后')
 q=[['运行','事件','原单调ns','与前一有钟事件间隔ns','原墙钟ISO或锚定推算(+08)','性质','G0','总钟','原件相对位置','不确定性']]
 last=None
 for n,t,l,k,c,note,wall in sorted(events,key=lambda x:x[1]):
  anchor=lines[runs[-1] if n=='03' else n][0]
  tm=datetime.fromisoformat(anchor['wall']).astimezone(timezone(timedelta(hours=8)))+timedelta(microseconds=(t-anchor['ns'])//1000)
  gap='' if last is None else t-last
  uncertain='单调钟起点'==l and n in runs[1:3]
  q.append([n,l,t,gap,wall or '~'+tm.isoformat(),c,'前跨段待裁定，暂全计' if uncertain else '计','同源暂全计，例外待批' if uncertain else '计',k,note+('；~以同运行首行锚定，非原时间戳' if not wall else '')])
  last=t
 for n,snap,orig in [(runs[0],'01/停点送审/事后进程快照.json','01/停点送审'),(runs[1],'02/停点审核/事后进程快照.json','02/停点审核')]:
  a=j(d/snap);q.append([n,'CIM观察，匹配'+str(a['matched']),'','',a['at'],'事后清理核查','计入对应跨段','同左',snap+'.at','无单调钟配对，不能确定全树退出'])
 for n,source in zip(runs[:3],['01/lock.json.auth、run01#2','02/freeze.json.JP、run02#1','03/v2/freeze.json.JP、debug01#1']):
  q.append([n,'JP授权关联，无签批时刻','','','','关联','包含于已计运行及前段','同左',source,'非恢复时间凭据'])
 for n,source in [('01','01/停点送审'),('02','02/停点审核'),('03','03/审核/06、01_JP正式裁定原文.txt')]:
  q.append([n,'正式送审至下次授权','','','','等待候选','仅净等待可排除','待裁定',source,'缺起止对，不按文件修改时间推定'])
 write('02_历史完整时间关联.csv',q)
 tree=[x for x in lines['03/formal'] if x.get('unit')=='formal.empty.tree']
 zero=next(x['confirmed_ns'] for x in tree if x['event']=='tree_empty')
 ns=10**9
 vals=[('01至账快照',stop1-r1),('01快照至02启钟混合段',r2-stop1),('02至末行',stop2-r2),('02末行至03启钟混合段',b-stop2),('失败调试',cl[0]-b),('调试间隔含修复',d2-cl[0]),('调通',cl[1]-d2),('核验放行间隔',f-cl[1]),('正式',cl[2]-f),('正式刷盘后至06',cut-cl[2])]
 assert sum(x for _,x in vals)==cut-r1
 vals+=[('01全段',r2-r1),('02全段',b-r2),('01全段减70秒',r2-r1-70*ns),('02全段减20秒',b-r2-20*ns),('03全段',cut-b),('分段累计',cut-b+90*ns),('首启连续累计',cut-r1),('两者差异',b-r1-90*ns),('正式末行累计',cl[-1]-r1),('长限起点累计',tree[0]['start']-r1),('长限归零累计',zero-r1),('相对最初G0超时',zero-r1-900*ns),('至06连续超时',cut-r1-900*ns),('至06总钟算术余额',2700*ns-(cut-r1))]
 write('03_两种计量口径差异对账.csv',[['序号','项目','整数纳秒','秒','性质']]+[[i,k,x,f'{x//ns}.{x%ns:09d}','分解（前十行互斥）' if i<=10 else '派生不可叠加'] for i,(k,x) in enumerate(vals,1)])
 print('chains',sum(map(len,lines.values())),len(q)-1,vals)
if __name__=='__main__':rebuild(Path(__file__).resolve().parent)
