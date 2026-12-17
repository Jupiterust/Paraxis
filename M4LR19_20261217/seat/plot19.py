from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
ink='#173647'
matplotlib.rcParams.update({'font.family':'Microsoft YaHei','text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1b6bf','xtick.color':'#425865','ytick.color':'#425865','font.size':10})
fig,axes=plt.subplots(1,3,figsize=(12,4.6),dpi=120)
fig.subplots_adjust(left=.035,right=.87,bottom=.22,top=.78,wspace=.15)
a,b=np.meshgrid(np.linspace(-7.3,7.3,640),np.linspace(-7.3,7.3,640))
rad=np.hypot(a,b)
fig.text(.04,.91,'J18C   /   根肩环面受载后的局部开口',weight='bold',fontsize=16)
fig.text(.04,.84,'RE / LC，螺纹初相位 240°，向局部 +x 偏心 4 μm；白色环段为未贴合区。',color='#546e7a')
for ax,m,l in zip(axes,['nom','hi','fixed'],['初夹 2.55 kN · 沉降 1 μm · 回松 1.02°','初夹 2.69 kN · 无损失','带载轴力强制 3.00 kN']):
 with np.load('seat_'+m+'_192.npz')as u:
  z=u['z'][0];x,y=u['theta'][0]
 depth=z+x*a+y*b
 pressure=np.where((rad<=7)&(rad>=6.01)&(depth>=0),depth*5e4,np.nan)
 im=ax.imshow(pressure,extent=(-7.3,7.3,-7.3,7.3),origin='lower',cmap='viridis',vmin=0,vmax=255)
 for r in [7,6.01]:ax.add_patch(Circle((0,0),r,fill=False,lw=.7,color=ink))
 gap=1000*(7*np.hypot(x,y)-z)
 p=(z+7*np.hypot(x,y))*5e4
 ax.text(0,0,f'最大开口 {gap:.3f} μm\n峰压 {p:.1f} MPa',ha='center',va='center')
 ax.set_title(l,fontsize=10)
 ax.set_axis_off()
fig.colorbar(im,cax=fig.add_axes([.90,.23,.018,.53]),label='法向压力 (MPa)')
fig.text(.04,.09,'理想平面环与单边线性接触模型，半径 6.01～7.00 mm。各图右方为截面局部 +x，上方为 +y。三图均非实测。',color='#546e7a')
fig.savefig('seat.png')
