from meter import *
m=j('A',P/'sources.json');w=j('A',Path(m['六输入、秩、配载与物理速度']));print([(x['key'],x['scale'],x['kind']) for x in w['row_keys']]);print(w['rank'].keys());print(w['wheels']);print(w['input_caps']);print(w['metric_coeff'].keys())
for k in ['C_轮带力变量索引.json','D_独立配载.json']:
 z=j('A',Path(m['Q₁几何与滚动']).parent/k);print(k,str(z)[:1000])
q=j('A',Path(m['四轮运动副及驱动来源']));print(q[0].keys());print(str(q[0])[-1100:])
r=Path(m['六输入、秩、配载与物理速度']).parent;print(txt('A',r/'audit_domains.py').split('def main')[0][:5100])
