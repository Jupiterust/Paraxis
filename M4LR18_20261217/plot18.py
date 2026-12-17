import matplotlib as m
m.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from audit17 import read,N
ink='#173647';teal='#007b74';rust='#ba542e';gold='#e69c38'
m.rcParams.update({'font.family':'Microsoft YaHei','text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b6bf','xtick.color':'#425865','ytick.color':'#425865','font.size':10})
fig,(a,b)=plt.subplots(1,2,figsize=(12.9,5.6),dpi=120,gridspec_kw={'width_ratios':[1.2,1]})
fig.subplots_adjust(left=.07,right=.97,bottom=.21,top=.73,wspace=.44)
fig.text(.04,.89,'J18C    /    连续槽唇与一体背环',fontsize=19,weight='bold')
fig.text(.04,.808,'左图为避开键槽与耳部的轴向半剖示意。右图取刚性套、初夹 2.55 kN，按每组 1152 项样本取最低值。',color='#526775')
def box(x,y,w,h,color):a.add_patch(Rectangle((x,y),w,h,fc=color,ec='none'))
box(2.6,3.5,1.59,1.65,ink);box(4.19,3.5,.35,1,ink);box(4.54,3.5,1.10,.785,ink);box(5.64,3.5,.8,1,ink)
box(2.6,5.17,.85,2.43,gold);box(3.45,5.18,.8,1.22,teal);box(4.25,4.6,.35,1.80,teal);box(4.67,4.285,.97,1.25,rust)
a.text(2.68,6.8,'端盖',color=ink);a.text(2.82,4.29,'轴端',color='white');a.text(3.55,5.83,'键片',color='white');a.text(4.83,4.89,'挡圈',color='white')
for s,xy,p in [('一体背环',(4.42,5.05),(3.72,7.15)),('0.07 间隙',(4.635,5.52),(4.92,6.5)),('完整槽唇',(6,4.45),(5.81,5.9))]:
 a.annotate(s,xy,xytext=p,arrowprops={'arrowstyle':'->','color':'#547383'},ha='center')
a.set(xlim=(2.6,6.6),ylim=(3.3,7.8),xlabel='端盖贴面向外  t  (mm)',ylabel='半径  (mm)',xticks=[2.6,3.45,4.19,4.60,5.64,6.44])
a.set_title('分选厚度 0.97 mm 的示例',loc='left',pad=10)
s=[r for r in read('joint') if r['source']=='loadedCouple' or r['source']=='spring/loadedFine' and r['mode']=='bedded']
for i,r in enumerate(s):
 for y,k,c in [(i-.17,'lowR',teal),(i+.17,'lowP',ink)]:
  x=N(r,k);b.barh(y,x-1900,left=1900,color=c,height=.29);b.text(x+3,y,f'{x:.1f}',va='center',fontsize=9)
b.set(xlim=(1900,2140),yticks=range(4),yticklabels=[str(t['h'])+' μm    '+str(t['back'])+'°'for t in s],xlabel='轴向力  (N)')
b.invert_yaxis();b.axvline(2000,color=rust,ls='--');b.set_title('绿色为无横载余紧，深蓝为带载轴力',loc='left',pad=10)
fig.text(.05,.05,'图中挡圈用矩形截面示意。虚线为 2 kN 比较线，未核定材料许用、装配工艺或实物寿命。',color='#526775')
fig.savefig('review.png')
