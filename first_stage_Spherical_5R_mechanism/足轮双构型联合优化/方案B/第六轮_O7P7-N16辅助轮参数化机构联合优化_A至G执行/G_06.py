from meter import *
import ast
d=txt('G',P/'deliver.py');mod=ast.parse(d);exp=next(n.value.args[1].value for n in mod.body if isinstance(n,ast.Expr) and isinstance(n.value,ast.Call) and getattr(n.value.func,'id','')=='md')
rep=P/'三方联合审核报告.md';out=txt('G',rep);assert out.replace('\r\n','\n')==exp.replace('\r\n','\n')
z=j('G',P/'05_独核与执行账.json');z['exceptions'].append('G_05交付文书的Windows CRLF与源文字LF导致字符串断言失败。G_06归一行尾后逐字复验通过，报告原字节与五项证据保留。此为文书回读，不涉及物理调用。');save('G',P/'05_独核与执行账.json',z)
names=sorted(k for k in P.iterdir() if k.is_file() and (k.suffix in ('.json','.py','.ps1','.md') or k.name.endswith('.out') and k.name not in ('G_06.out',)))
summary={}
for p in names:
 buf=src('G',p);summary[p.name]=dict(bytes=len(buf),SHA256=hashlib.sha256(buf).hexdigest().upper())
save('G',P/'交付指纹清单.json',summary)
print('主要审核文件与哈希',[(n,v) for n,v in summary.items() if n[:2] in ('01','02','03','04','05') or n=='三方联合审核报告.md'])
reserve('G','G封账并由包级监控记录完整单调时间');(P/'G.close').touch()
