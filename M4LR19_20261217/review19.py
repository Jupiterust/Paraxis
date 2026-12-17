import matplotlib as m
m.use('Agg')
from matplotlib import pyplot as plt
from audit17 import read,N
ink='#173647';teal='#007b74';rust='#ba542e';gold='#e69c38'
m.rcParams.update({'font.family':'Microsoft YaHei','text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b6bf','xtick.color':'#425865','ytick.color':'#425865','font.size':10})
fig,(a,b)=plt.subplots(1,2,figsize=(12.9,5.6),dpi=120)
fig.subplots_adjust(left=.105,right=.94,bottom=.235,top=.71,wspace=.4)
fig.text(.04,.88,'J18C    /    两个容易漏看的装配风险',fontsize=19,weight='bold')
fig.text(.04,.805,'左图是 0.05° 倾斜下的轴向装入余量。右图为理想根肩环面，按每组 1152 个受载样本取最大开口面积占比。',color='#526775')
a.set_title('挡圈必须按实测窗口找中',loc='left',pad=12)
v=read('stroke')
for k,c,label in [('nominal',rust,'固定中心'),('individual',teal,'逐件找中')]:
 x=[.96,.97,.98,1.0];y=[min(N(t,k)for t in v if N(t,'h')==h and N(t,'tilt')==.05)*1000 for h in x]
 a.plot(x,y,'o-',color=c,label=label)
 for u,z in zip(x,y):a.text(u,z+(1 if c==teal else -2.6),f'{z:+.1f}',ha='center',color=c)
a.axhline(0,color=ink,ls='--',lw=.8);a.set(xticks=x,xlabel='实测总厚度  (mm)',ylabel='中心向较紧一侧的剩余空间  (μm)',ylim=(-20,23),xlim=(.955,1.005))
a.legend(frameon=False,loc='upper right')
b.set_title('提高夹紧力仍无法保证整圈贴合',loc='left',pad=12)
p={t['mode']:t for t in read('seat/summary')}
for j,k in enumerate(['nom','hi','clamp','fixed']):
 t=p[k];h=N(t,'areaMax')
 b.barh(j,h,color=teal if j<2 else '#55768a',height=.58)
 b.text(h-1,j,f'{h:.1f}%',ha='right',va='center',color='white',weight='bold')
 b.text(h+1,j,t['open']+' 例',va='center')
b.set(yticks=range(4),yticklabels=['初夹 2.55 kN *','初夹 2.69 kN','初夹 3.00 kN','固定轴力 3 kN'],xlabel='最大开口面积占比  (%)',xlim=(0,71));b.invert_yaxis()
fig.text(.04,.044,'* 初夹 2.55 kN 组取沉降 1 μm、回松 1.02°，其余组无损失。条旁为出现局部张开的样本数。固定轴力仅作诊断。',color='#526775')
fig.savefig('review.png')
