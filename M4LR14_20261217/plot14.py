import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle,Polygon
from joint12 import table,np
mpl.rcParams.update({'font.family':'Microsoft YaHei','text.color':'#112f46','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#acbbc6','xtick.color':'#425865','ytick.color':'#425865','font.size':11})
fig,ax=plt.subplots(1,2,figsize=(12.6,5.1),dpi=140)
fig.subplots_adjust(left=.06,right=.965,bottom=.22,top=.73,wspace=.23)
fig.text(.043,.90,'J14C    /    止口接触条件与预紧保持',weight='bold',fontsize=19)
fig.text(.044,.81,'三圈投影牙面   ·   止口跨距 2.30 mm   ·   24 列工程试算   ·   每档按最不利列汇总',color='#42617b')
r=table('summary14')
for a in ax:
 a.set_axisbelow(True);a.grid(axis='y',color='#e1e8ec')
def data(u,c=0):
 rows=[t for t in r if float(t['gap_um'])==5 and int(t['N'])==3 and float(t['um'])==u and float(t['extra_um_kN'])==c]
 return sorted(rows,key=lambda t:float(t['P0']))
v=data(0)
x=[float(t['P0'])for t in v];y=[float(t['critical_um'])for t in v]
a=ax[0]
a.bar(range(6),y,color='#117971',width=.65)
for i,u in enumerate(y):a.text(i,u+.04,'%.3f'%u,ha='center')
a.set_xticks(range(6),list(map(int,x)))
a.set_ylim(0,1.25);a.axhline(1,ls='--',color='#c55c26')
a.text(2.5,1.07,'对照间隙 1 μm   /   名义间隙 5 μm 在图外',ha='center',color='#ac4d19')
a.set_title('产生止口力偶所需的单边间隙上限  /  μm',loc='left',pad=11)
a=ax[1];a.set_title('沉降 5 μm 后的最低剩余预紧  /  N',loc='left',pad=11)
for t,c,label in [(0,'#c55c26','原柔度'),(5,'#117971','假设额外 5 μm/kN 轴向柔度')]:
 v=[z for z in data(5,t) if 2000<=float(z['P0'])<=3000]
 a.plot([float(z['P0']) for z in v],[float(z['low'])for z in v],'-o',color=c,label=label,lw=2)
 for z in v:a.annotate('%d'%round(float(z['low'])),(float(z['P0']),float(z['low'])),xytext=(0,9),textcoords='offset points',ha='center')
a.set_ylim(800,3100);a.set_xticks([2000,2500,3000]);a.legend(frameon=False,loc='upper left',fontsize=9)
for a in ax:a.set_xlabel('初始预紧试值  /  N')
fig.text(.047,.04,'左图取恰好接触的临界值，实际分载要求间隙更小。右图的附加柔度尚无对应实体。',color='#47617a')
fig.savefig('preload.png')
fig=plt.figure(figsize=(12,5.5),dpi=145)
a=fig.add_axes([.05,.06,.90,.73]);a.set_xlim(-.83,5.8);a.set_ylim(2.8,7.55);a.axis('off')
fig.text(.048,.90,'J14C    /    短盖与轴颈局部剖面',weight='bold',fontsize=18)
fig.text(.049,.82,'尺寸单位 mm    ·    上半剖示意    ·    轴向 t 向右增大    ·    省略真实牙型与销尾限位台    ·    径向放大',color='#42617b')
def rect(x,y,w,h,c):a.add_patch(Rectangle((x,y),w,h,fc=c,ec='white',lw=.7))
def dim(x,u,y,label):
 a.annotate('',xy=(u,y),xytext=(x,y),arrowprops=dict(arrowstyle='<->',color='#3a5162',shrinkA=0,shrinkB=0))
 a.text((x+u)/2,y+.05,label,ha='center',va='bottom',size=10)
for x in [0,2.0,2.2,2.58,3.4,4.22,5.0]:
 a.axvline(x,.1,.91,color='#b0bec9',lw=.75,ls='--',zorder=-5)
a.add_patch(Polygon([(-.82,3.83),(-.16,3.5),(5.35,3.5),(5.35,5.15),(2,5.15),(2,5.5),(.30,5.5),(.30,5.15),(-.16,5.15),(-.16,6),(-.82,6)],fc='#415f79'))
rect(-.82,6.01,.82,.75,'#44958c')
a.add_patch(Polygon([(0,5.51),(2,5.51),(2,5.58),(2.2,5.58),(2.2,5.155),(2.50,5.155),(2.5,5.2),(4.3,5.2),(4.3,5.155),(5,5.155),(5,6.65),(0,6.65)],fc='#e6a45e'))
rect(.4,5.22,1.5,.32,'#f8d6a7')
for x in np.arange(.4,1.89,.125):a.plot([x,x+.08],[5.23,5.52],color='#92522e',lw=.8)
rect(2.58,3.48,1.64,3.18,'white');rect(2.6,3.18,1.6,3.65,'#af453d')
for x,w in [(2.2,.3),(4.3,.7)]:rect(x,5.155,w,.24,'#00877e')
rect(2.,5.51,.2,.07,'#b1453a')
a.text(3.4,4.95,'Ø1.60 横销',ha='center',color='white')
a.text(1.1,4.05,'空心轴端  Ø10.30 / 7',ha='center',color='white')
a.text(1.115,5.85,'有效牙长试值 1.50',ha='center');a.text(-.41,6.29,'挡肩套',color='white',ha='center')
a.text(4.65,5.8,'后止口',ha='center');a.text(2.35,5.8,'前止口',ha='center',size=9)
dim(2.2,2.58,6.92,'隔离 0.38');dim(0,2,6.92,'牙区包络');dim(4.3,5,6.92,'0.70')
dim(0,5,2.93,'短盖总长 5.00')
fig.savefig('section.png')

