import matplotlib as m
m.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle,Circle
from audit16 import read
ink='#183347';teal='#007b74';rust='#ad4626'
m.rcParams.update({'font.family':'Microsoft YaHei','text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b6bf','xtick.color':'#425865','ytick.color':'#425865','font.size':10})
fig,(a,b)=plt.subplots(1,2,figsize=(12.3,5.0),dpi=123,gridspec_kw={'width_ratios':[1.16,1]})
fig.subplots_adjust(left=.045,right=.97,bottom=.235,top=.755,wspace=.24)
fig.text(.04,.89,'J16T    /    销孔两侧空间与预紧保持',weight='bold',fontsize=19)
fig.text(.04,.809,'左侧为展开示意，轴向尺寸单位 mm。右侧为 2～3 kN 试比较窗，含复装分档和预紧散差。',color='#526775')
a.set_xlim(1.87,5.27);a.set_ylim(-.35,2.16);a.axis('off')
for y,r,t,i in [(1.37,.82,'盖内壁','槽末 2.35'),(.35,1.26,'止台侧','盖尾 5.00')]:
 a.add_patch(Rectangle((1.92,y),3.08,.30,facecolor='#dae8ec'))
 if r<1:a.add_patch(Rectangle((2.05,y),.3,.3,facecolor='#cd784c'));a.text(1.92,y-.17,i,color=rust)
 else:a.text(4.55,y-.17,i)
 a.add_patch(Rectangle((3.45-r,y),2*r,.30,facecolor=teal if r<1 else ink))
 a.text(3.45,y+.15,t+('   Ø1.64 孔' if r<1 else '   Ø2.52 止台'),color='white',ha='center',va='center')
 l,h=(2.35,2.63) if r<1 else (4.71,5.)
 a.plot([l,l,h,h],[y+.31,y+.53,y+.53,y+.31],color=rust)
 a.text((l+h)/2,y+.57,f'{h-l:.2f}',ha='center',color=rust,weight='bold')
a.plot([3.45]*2,[.68,1.35],ls=':',c=ink)
a.text(3.53,1,'销心 3.45',va='center')
a.text(1.92,-.21,'扣差后两处各余 0.255 和 0.265',color=rust,weight='bold')
b.axhspan(2,3,color='#e0f2ef')
for j,label in enumerate(['T','S','K2','K4','K6']):
 for i,h in enumerate([2,5]):
  v=next(t for t in read('fitSummary') if t['label']==label and int(t['h'])==h)
  y=[float(v[k])*.001 for k in ['minRet','maxInitial']]
  b.plot([j+(-.10,.1)[i]]*2,y,c=(teal,rust)[i],marker='o',lw=2,ms=4,label=f'沉降 {h} μm'if not j else None)
b.set_xticks(range(5),['原套','S54','K2','K4','K6']);b.set_ylim(1.6,3.65);b.set_ylabel('无横载夹紧力范围  /  kN')
b.legend(ncol=2,frameon=False,loc='upper center')
fig.text(.04,.05,'K2、K4、K6 为额外柔度假设，尚无对应实体。图中未体现横销余量、根肩张开或疲劳限制。',fontsize=10,color='#526775')
fig.savefig('review.png')
