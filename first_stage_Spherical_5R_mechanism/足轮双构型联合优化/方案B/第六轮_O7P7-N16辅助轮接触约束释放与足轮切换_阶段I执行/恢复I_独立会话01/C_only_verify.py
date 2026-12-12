from meter import *
S='C';reserve(S,'C03 readback failure, only newline verification retry; no repeated C target');emit(S,'failed',label='C_03',reason='Windows write_text CRLF versus literal LF in strict readback; four deliverables already saved; all 22/5/1 allocations locked.')
raw=src(S,P/'04_联合审核决策页.md');source=src(S,P/'C_finish_retry.py').decode('utf8');opening='doc=f'+chr(34)*3;body=source.split(opening,1)[1].split(chr(34)*3,1)[0].replace('\r\n','\n');assert raw.decode('utf8').replace('\r\n','\n')==body;assert raw.count(b'\r\n')>0;emit(S,'success',label='text round-trip via UTF-8 and CRLF; original decision file preserved')
files=['01_W0基线与接口源键.json','02_五模型八分支速度提升及对偶.json','03_同任务效率载荷与工程接口.json','04_联合审核决策页.md','B_12证书与同任务见证.json','B_工作量及终检.json'];fmap={k:hashlib.sha256(src(S,P/k)).hexdigest().upper() for k in files}
cs={}
for e in events():
 if e['event']=='reserve':
  d=cs.setdefault(e['stage'],{});k=e['category'];d[k]=d.get(k,0)+e['qty']
assert cs['C']['interface']==22 and cs['C']['demand_card']==5 and cs['C']['decision']==1
save(S,P/'终检及工作量.json',dict(hashes=fmap,counts=cs,physical_calls=0,poses=0,cad=0,loads=0,former_A=26.5339169,execution_errors=['首次独立 A 预占函数错误停点，经JP授权恢复','恢复后空数据预期失败与超时均已记录','C_01 脚本括号错误，未读源及预占C业务','C_03 输出决策页后 CRLF 与 LF 严格断言失败，C_04 仅按原文行尾归一复验，核验原始文件指纹；未重跑22/5/1'],record='各包实耗见guard.jsonl，A累计另加首次记录；收到审核后方可结项'))
print(cs)
