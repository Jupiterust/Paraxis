import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import csv
def read(k):return list(csv.DictReader(open(k+'.csv',encoding='utf-8-sig')))
ink='#183347';teal='#007b74';orange='#b34f24'
mpl.rcParams.update({'font.family':'Microsoft YaHei','text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c4d0d6','xtick.color':'#425865','ytick.color':'#425865','font.size':11})
f,(a,b)=plt.subplots(1,2,figsize=(12.5,5),dpi=135)
f.subplots_adjust(left=.07,right=.963,bottom=.23,top=.71,wspace=.24)
f.text(.057,.88,'J3    /    退刀槽与弹性套的取舍',fontsize=19,weight='bold')
f.text(.057,.793,'M4-L15     •     J15D 局部尺寸挑战与 24 列载荷试算     •     材料、工艺和预紧力均待验证',color='#526775')
r=read('allocation');x=[float(t['G'])for t in r]
for k,s,c in [('worstWall','至销孔轴向距离',ink),('cutter','理想刀具余量',teal)]:
 y=[float(t[k])for t in r];a.plot(x,y,c=c,lw=2.3,label=s)
 for j in [2,7]:
  a.scatter(x[j],y[j],c=c,s=35,zorder=4)
  a.annotate(f'{y[j]:.3f}',(x[j],y[j]),xytext=(0,9),textcoords='offset points',ha='center',color=c)
for j,n in [(2,'D'),(7,'D35')]:
 a.axvline(x[j],c='#adbfc6',ls=':',zorder=0)
 a.text(x[j],.315,n,ha='center',weight='bold')
a.set(xlim=(2.277,2.432),ylim=(-.025,.348),xlabel='退刀槽终点距盖面  /  mm',ylabel='扣除试设尺寸偏差后  /  mm')
a.legend(loc='center left',frameon=False,fontsize=9);a.axhline(0,c='#bbcbd1',lw=1)
for e,c in [(210000,ink),(110000,teal),(75000,orange)]:
 y=min(float(t['ret'])for t in read('retained') if int(t['Et'])==e and float(t['p'])==2500 and float(t['lead'])==0 and float(t['h'])==.005)
 x=next(float(t['line'])for t in read('envelope')if int(t['Et'])==e and t['P0']=='2500'and float(t['h'])==.005)
 b.scatter(x,y,s=120,c=c,zorder=3)
 b.annotate(f'{e//1000} GPa  /  {y:.0f} N',(x,y),xytext=(-10,12),textcoords='offset points',ha='right'if e==75000 else 'left',weight='bold',color=c)
b.set(xlim=(60,210),ylim=(1400,2050),xlabel='受载径向线载峰值  /  (N/mm)',ylabel='沉降后无外载最低余紧  /  N')
b.grid(color='#e3ebed');b.axhline(2000,ls='--',lw=1.2,c=orange);b.text(61,1960,'2 kN 试比较下界',color=orange,fontsize=9)
f.text(.058,.047,'左图仅比较轴向空间，未校核孔边疲劳。右图初始 2.5 kN、沉降 5 μm，横纵坐标分别取包络，峰值可来自不同载荷列。',fontsize=10,color='#526775')
f.savefig('review.png')
