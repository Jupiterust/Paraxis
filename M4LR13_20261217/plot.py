import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from joint12 import table
import numpy as np
mpl.rcParams.update({'font.family':'Microsoft YaHei','text.color':'#112f46','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#acbbc6','xtick.color':'#425865','ytick.color':'#425865','font.size':11})
fig,ax=plt.subplots(1,2,figsize=(12,4.95),dpi=148)
fig.subplots_adjust(left=.072,right=.97,bottom=.22,top=.72,wspace=.25)
fig.text(.048,.89,'J3   /   增加预紧能减少张开，也会抬高轴颈应力',weight='bold',fontsize=18)
fig.text(.05,.804,'J13C    ·    24 个载荷列    /    刚接压盖    /    各指标分别取包络    /    六档均为试算',color='#42617b')
r=[t for t in table('end') if t['case']=='j13']
v=[max(float(t['minPeak3'])for t in table('annular') if t['case']=='j13'and t['P0']==u['P0'])for u in r]
x=np.array([float(t['P0'])for t in r])
for a in ax:
 a.set_axisbelow(True);a.grid(axis='y',color='#e1e8ec')
 a.set_xlabel('装配预紧试值  /  N');a.set_xticks([0,500,1000,2000,4000])
for k,label,c in [('openRoot','根肩','#117971'),('openCap','压盖','#c55c26')]:
 ax[0].plot(x,[int(t[k])for t in r],'-o',color=c,lw=2,label=label)
ax[0].set_title('端面出现张开的载荷列数',loc='left',pad=11)
ax[0].set_yticks([0,6,12,18,24]);ax[0].legend(frameon=False)
ax[1].set_title('螺纹与退让段的受力指标  /  MPa',loc='left',pad=11)
ax[1].plot(x[1:],v[1:],'-o',lw=2,color='#117971',label='三牙投影峰压下界')
ax[1].plot(x[1:],[float(t['neck'])for t in r[1:]],'-o',lw=2,color='#c55c26',label='退让段名义拉弯')
ax[1].legend(frameon=False)
fig.text(.05,.042,'右图仅列 250 N 及以上。零预紧时偏心逼近螺纹外缘，理想压力模型已不适合估计实际峰值。',color='#42617b')
fig.savefig('comparison.png')

