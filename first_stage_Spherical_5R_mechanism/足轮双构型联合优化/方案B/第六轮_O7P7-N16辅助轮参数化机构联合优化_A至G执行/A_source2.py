from meter import *
pack='A';task=one('A',BASE/'第六轮_任务书待联合审核','*辅助轮参数化机构联合优化*A-G正式执行任务书*待三方签批.md');md=txt('A',task);hashes=re.findall(r'^- \[(.*?)\]\(<(.*?)>\)　([\d,]+) 字节，`([A-F0-9]{64})`',md,flags=re.M);assert len(hashes)==13;data={}
for key,rel,n,h in hashes:
 p=(task.parent/rel).resolve();raw=src('A',p);assert len(raw)==int(n.replace(',','')) and hashlib.sha256(raw).hexdigest().upper()==h;data[key]=str(p)
auth=one('A',task.parent,'*辅助轮参数化机构联合优化_A-G_v1.0_三方签批与JP原始执行授权关联.md');print(txt('A',auth)[:300])
qdir=Path(data['C_同点原始向量.npz']).parent;vel=Path(data['A_Q1速度和三域.json']).parent
for p in [qdir/'static.py',qdir/'geometry.py',qdir/'model.py',vel/'audit_domains.py']:
 s=txt('A',p);print(p.name,[x for x in s.splitlines() if x.startswith('def ')])
for pp in [BASE/'第六轮_O7P7-N16三轮支撑空间协调降足与偏航窗口效率',BASE/'第六轮_O7P7-N16三轮支撑空间多目标效率边界与杆轴代理']:
 reserve('A','locate required archived full spatial rows and vectors '+str(pp)); print(pp,[(p.name) for p in pp.glob('*.py')])
s=txt('A',qdir/'static.py');print(s[:6500]);print(txt('A',vel/'audit_domains.py')[5000:9100])
save('A',P/'signed.json',data)

