import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
ink="#173447";teal="#087e77";rust="#b35225"
mpl.rcParams.update({'font.family':'Microsoft YaHei','text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b6bf','xtick.color':'#425865','ytick.color':'#425865','font.size':10})
fig,(a,b)=plt.subplots(ncols=2,figsize=(12.6,5.1),dpi=125,gridspec_kw={'width_ratios':[.92,1.28]})
fig.subplots_adjust(left=.06,right=.975,bottom=.21,top=.72,wspace=.30)
fig.text(.043,.89,'J18C    /    开口两端的载荷集中',fontsize=19,weight='bold')
fig.text(.043,.805,'703 N 轴向接管试算    ·    开口弦 4 mm    ·    槽唇两缘各扣 0.04 mm 支承宽度    ·    细网格 8928 个实体单元',color='#526775')
with np.load('joint81.npz')as q:
 X=q['X'];ele=q['ele'];part=q['part'];y=X[ele];jj=np.isclose(y[:,:,1],0)&(y[:,:,0]<0)
 for kind,name,color in zip([0,1,2],['止退片','挡圈','轴端'],[teal,rust,ink]):
  k=(part==kind)&(jj.sum(1)==4)
  p=y[k][jj[k]].reshape(-1,4,3)[:,[0,1,3,2]]
  a.add_collection(PolyCollection(np.stack([p[:,:,2],-p[:,:,0]],axis=-1),facecolor=color,edgecolor='#ffffff',linewidth=.45))
 for x,r,name in [(4.02,5.86,'止退片'),(5.15,5.07,'挡圈'),(5.83,3.83,'轴端')]:
  a.text(x,r,name,ha='center',va='center',color='white')
 a.set(xlim=(3.3,6.56),ylim=(3.3,6.55),xlabel='轴向 t  (mm)',ylabel='半径  (mm)')
 a.set_aspect('equal')
 a.set_title('开口对面的轴向剖面',pad=10)
for i,name,col in [(0,'均压',teal),(1,'向开口偏载',rust)]:
 with np.load('joint8'+str(i)+'.npz')as q:
  j=q['type']==1;xyz=q['X'][q['pair'][j,0]]
  angle=np.round(np.degrees(np.arctan2(xyz[:,1],xyz[:,0])),6)
  x=np.unique(angle); x-=min(x)
  y=[np.max((q['fc'][j]/q['A'][j])[angle==r])for r in np.unique(angle)]
  b.plot(x,y,marker='.',ms=5,color=col,label=name)
b.axvspan(0,15,color='#f4e5d5',zorder=-1);b.text(20,1020,'偏载时两端各 15° 共承担 32.2%',color=rust)
b.set(xlim=(-1,155),ylim=(0,1300),xlabel='从开口端点沿圆周的夹角  (°)',ylabel='各角度的径向最大接触压力  (MPa)')
b.legend(frameon=False,loc='upper right')
b.set_title('挡圈与槽唇接触压力',pad=10)
fig.text(.045,.045,'按半环对称和给定压强加载。未纳入圈耳、自由态夹持与实际接触圆角。节点峰值依赖网格和接触刚度。',color='#526775')
fig.savefig('chart.png')
