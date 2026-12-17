from solver import *
s=Path('REPORT.md')
m=s.read_text('utf-8').split('## 网格细化对照')[0].rstrip()
m+="""

## 网格细化对照

|最大网格 mm|版本|自由度含固定|平移峰值 μm|转角峰值 °|功指标峰值 N·mm|功指标相对同网格原板变化|控制电机及工况|
|---|---|---:|---:|---:|---:|---:|---|
"""
rows=rd('flexrear')
for r in rows:
 h=r['h']
 if r['name']=='stock':b=float(r['work'])
 m+=f"|{h}|{r['name']}|{r['n']}|{1000*float(r['U']):.4f}|{float(r['R']):.6f}|{float(r['work']):.4f}|{float(r['work'])/b-1:+.2%}|{r['motor']} / {r['case']}|\n"
m+='\n功指标控制点 704 是 S0、fit=1、mask=0。仅用于给定边界下的替代方案比较。线性四面体随细化柔度仍变化，局部应力、疲劳及接触精度均未收敛验证。'
if len(rows)==9:
 m+='最末次细化后三种功指标分别变化 '+ '、'.join(f"{float(rows[i]['work'])/float(rows[i-3]['work'])-1:+.2%}"for i in [6,7,8])+'。'
 m+='九个独立刚度矩阵，合计 54 个单位右端，按线性叠加投影 9×6656 个端口载荷。'
s.write_text(m+'\n',encoding='utf-8')

