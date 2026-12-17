import matplotlib as m
m.use('Agg')
from matplotlib import pyplot as plt
from audit17 import read,N
ink='#183347';teal='#007b74';rust='#ad4626'
m.rcParams.update({'font.family':'Microsoft YaHei','text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b6bf','xtick.color':'#425865','ytick.color':'#425865','font.size':10})
fig,(a,b)=plt.subplots(1,2,figsize=(12.5,5.1),dpi=120)
fig.subplots_adjust(left=.13,right=.96,bottom=.20,top=.71,wspace=.46)
fig.text(.04,.87,'J3    /    装入余量与预紧保持要分开检查',weight='bold',fontsize=19)
fig.text(.04,.79,'左图取 30 μm 名义单边间隙和 0.10° 配片相位误差。右图为带横载时最低轴向力，初始取 2.73 kN。',color='#526775')
a.set_title('J17W   片与槽配作',loc='left',pad=12)
for i,r in enumerate(t for t in read('fitEnvelope') if N(t,'half')==30):
 x=N(r,'tol');y=N(r,'outer')
 a.bar(x,y,width=.65,color=teal if y>0 else rust)
 a.text(x,y+(.7 if y>0 else -1.7),f'{y:+.1f}',ha='center')
a.set(ylim=(-11,13),xticks=[4,5,6,7,8,10],xlabel='单项双向公差的半宽  (μm)',ylabel='外舌可分配的单侧间隙  (μm)')
a.axhline(0,color=ink,lw=.7)
b.set_title('退让与沉降    /    2 kN 比较线',loc='left',pad=12)
d={r['mode']:N(r,'loadedMin')/1000 for r in read('summary')}
for i,(k,l) in enumerate(zip(['asSet','gap','one','wide','full','five'],['0°','0.615°','1.10°','1.20°','1.892°','0°'])):
 y=d[k];b.barh(i,y-1.55,left=1.55,height=.55,color=teal if y>=2 else rust)
 b.text(y+.015,i,f'{y:.3f}',va='center')
b.set(yticks=range(6),yticklabels=['2 μm     '+u for u in ['0°','0.615°','1.10°','1.20°','1.892°']]+['5 μm          0°'],xlim=(1.55,2.51),xlabel='最低带载轴向力  (kN)')
b.invert_yaxis();b.axvline(2,color=ink,ls='--',lw=.9)
fig.text(.04,.035,'正间隙仍须校验相位与松向空转。卸去横载后的残余预紧另见报告。各列取独立样本下限，未包含键舌弹性变形、磨损或夹紧力实测。',color='#526775')
fig.savefig('review.png')
