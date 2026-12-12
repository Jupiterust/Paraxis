from pathlib import Path
import json,math
import numpy as np,cv2
from numba import njit
from PIL import Image,ImageDraw,ImageFont
wd=Path.cwd();out=wd/'JP_E0';out.mkdir(exist_ok=True)
read=lambda f:json.loads((wd/f).read_text('utf-8-sig'))
ll=read('B_最终原生显示及质量索引.json'); idx=ll['components']; geo=read('../A_E0原生刚体注册与双侧接口.json')['E0']['L']['geometry']
mats={}
for k,c in idx.items():
 tr=np.array(c['transform']);tri=np.fromfile(wd/'B_原生显示网格'/(c['part']+'.f32'),dtype='<f4').reshape(-1,3,3)
 mats[k]=tri@(tr[:9].reshape(3,3))*1000+1000*tr[9:12]
def color(k):
 s=k.split('.')[-1]
 if s.startswith('M') or '_case' in s:return [203,87,66]
 if '_rod' in s or 'eye' in s:return [60,153,124]
 if s in ('wheel','aux_wheel'):return [74,80,89]
 if s=='footplate':return [225,166,66]
 if s.startswith('clamp') or s.startswith('bridge'):return [104,137,166]
 if s in ('OC','OD','CPE','CPE_other','DP'):return [89,149,184]
 if s=='hip_reference':return [147,156,169]
 return [158,166,181]
@njit
def raster(c,d,t,colors):
 H,W=d.shape
 for i in range(len(t)):
  p=t[i]; x0,y0,z0=p[0];x1,y1,z1=p[1];x2,y2,z2=p[2]
  area=(x1-x0)*(y2-y0)-(y1-y0)*(x2-x0)
  if abs(area)<1e-7:continue
  for y in range(max(0,int(np.floor(min(y0,y1,y2)))),min(H,int(np.ceil(max(y0,y1,y2)))+1)):
   for x in range(max(0,int(np.floor(min(x0,x1,x2)))),min(W,int(np.ceil(max(x0,x1,x2)))+1)):
    u=((x+.5-x0)*(y2-y0)-(y+.5-y0)*(x2-x0))/area
    v=((x1-x0)*(y+.5-y0)-(y1-y0)*(x+.5-x0))/area
    if u>=0 and v>=0 and u+v<=1:
     z=z0+u*(z1-z0)+v*(z2-z0)
     if z>d[y,x]:
      d[y,x]=z
      for j in range(3):c[y,x,j]=colors[i,j]
def unit(a):return np.array(a)/np.linalg.norm(a)
def projection(vx,vy):
 ex=unit(vx);ez=unit(np.cross(ex,vy));ey=np.cross(ez,ex);return np.array([ex,ey,ez]).T
def pane(size,keys,R,limit=None,section=None):
 W,H=size; sel={k:mats[k] for k in keys};pts=np.concatenate(list(sel.values())).reshape(-1,3)@R
 if not limit:
  lo=pts[:,:2].min(0);hi=pts[:,:2].max(0); ctr=(lo+hi)/2; span=(hi-lo)*1.05
 else:ctr=np.array(limit[:2]);span=np.array(limit[2:])
 sc=min((W-38)/span[0],(H-32)/span[1]); buf=np.full((H,W,3),250,dtype=np.uint8); depths=np.full((H,W),-np.inf)
 def screen(a):return np.stack([(a[...,0]-ctr[0])*sc+W/2, H/2-(a[...,1]-ctr[1])*sc,a[...,2]],axis=-1)
 for k,tri in sel.items():
  v=tri@R;n=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]); ln=np.linalg.norm(n,axis=1); n/=np.maximum(ln,1e-12)[:,None];light=.62+.35*np.abs(n@unit([-.4,.7,.8]));col=(np.array(color(k))[None,:]*light[:,None]).clip(0,255).astype(np.uint8)
  if section is None:raster(buf,depths,screen(v),col)
  else:
   d=v[:,:,2]-section;mask=(d.max(axis=1)>=0)&(d.min(axis=1)<=0)
   for a,dd in zip(v[mask],d[mask]):
    ends=[]
    for j in range(3):
     q=(j+1)%3
     if dd[j]*dd[q]<=0 and abs(dd[j]-dd[q])>1e-10:ends.append(screen(a[j]+dd[j]/(dd[j]-dd[q])*(a[q]-a[j]))[:2])
    if len(ends)>=2:cv2.line(buf,tuple(np.rint(ends[0]).astype(int)),tuple(np.rint(ends[1]).astype(int)),tuple(int(x*.82) for x in color(k)),2,cv2.LINE_AA)
 return Image.fromarray(buf),lambda p:screen(np.asarray(p)@R)[:2],sc
def font(s):return ImageFont.truetype('C:/Windows/Fonts/msyh.ttc',s)
def page(num,title,sub):
 im=Image.new('RGB',(1280,1100),'white');d=ImageDraw.Draw(im);d.text((38,20),'PARAXIS    /    O7P7–N16    /    W0',font=font(20),fill='#527088');d.text((36,56),title,font=font(34),fill='#162936');d.text((40,114),sub,font=font(21),fill='#334955');return im
def footer(im,lines):
 d=ImageDraw.Draw(im);d.line((36,940,1244,940),fill='#c1ced3',width=2)
 for i,s in enumerate(lines):d.text((40,954+i*37),s,font=font(20),fill='#203947')
def save(im,n):im.save(out/(n+'.png'))
allk=list(mats); lk=[k for k in mats if k.startswith('L.')];L=np.asarray
front=projection([0,1,0],[0,0,1]);side=projection([1,0,0],[0,0,1]);cpe=unit(np.array(geo['E'])-geo['C'])
for i,title,sub,R,n in [(1,'共同站姿 · 整机正视','沿世界 −X 观察，横向为世界 +Y。左侧为物理 L，右侧为物理 R。',front,'01_整机正视'),(2,'共同站姿 · 整机侧视','自世界 −Y 一侧朝 +Y 观察，图中向右为世界 +X。左右腿在共同站姿投影重合。',side,'02_整机侧视')]:
 im=page(i,title,sub);vw,_,_=pane((1204,750),allk,R);im.paste(vw,(38,170));footer(im,['数学配置 I/A_C_000  ·  机身高 800 mm  ·  双足贴地  ·  12 轴冻结定姿','红色为执行器参考外形或占用包络，绿色为足踝传动杆，黄色为足板。机身以髋安装基准表示。','视图由已保存原生装配实体三角面正投影生成。外廓、夹持与实体承载另行取证。']);save(im,n)
local=[k for k in lk if k.split('.')[-1].startswith(('N','clamp','bridge')) or k in ('L.CPE','L.CPE_other')]
im=page(3,'左足 · 分叉前单杆安装剖面','剖切面穿过左侧 CPE 中心线和 F，法向为世界 Y；下图为同站位局部侧视。')
pos=np.array(geo['F']); vp,px,sc=pane((1204,465),local,side,[pos[0],pos[2],132,72],section=125.)
im.paste(vp,(38,170));dd=ImageDraw.Draw(im)
def pointer(d,off,xy,text,tx,ty):
 pt=(int(xy[0]+off[0]),int(xy[1]+off[1]));d.line((pt[0],pt[1],tx,ty+12),fill='#6a3430',width=2);d.ellipse((pt[0]-3,pt[1]-3,pt[0]+3,pt[1]+3),fill='#ad4030');d.text((tx+4,ty-6),text,font=font(18),fill='#592c27')
pointer(dd,(38,170),px(pos-3*cpe),'第一段受力带',75,225);pointer(dd,(38,170),px(pos+3*cpe),'第二段受力带',930,520)
v2,_,_=pane((1204,266),local,side,[pos[0]+5,pos[2]-12,170,70]);im.paste(v2,(38,655))
footer(im,['AA2_CPE-1 分叉前 Ø12 mm 单杆 · 局部 z 从 C 朝分叉增加。','允许段 218.2～234.0 mm；名义受力带 224～228、230～234 mm；F 站位 229.0 mm。','分叉端名义余量 0 mm。夹持环、支座与电机为简化体或包络。几何尺寸详见数值回测。']);save(im,'03_CPE局部安装剖视')
im=page(4,'左足 · 公共输出轴端视','上图沿公共轴观察，两独立输出中心重合投影。下图垂直公共轴观察，显示轴向距离。')
v,_,_=pane((1204,370),local,side,[pos[0]+5,pos[2]-14,160,86]);im.paste(v,(38,170));ax=projection([0,1,0],[0,0,1]);v,px,sc=pane((1204,365),local,ax,[-125,303,160,85]);im.paste(v,(38,552));d=ImageDraw.Draw(im)
for j,p in enumerate(geo['O']):
 xy=px(p);pointer(d,(38,552),xy,'O'+str(j+1)+(' → +Y' if j==0 else ' → −Y'),920 if j==0 else 95,585)
footer(im,['左足输出 1 指向 +Y，输出 2 指向 −Y；右足符号相反。两足分别使用归档物理外向角。','两输出名义中心距 120 mm，公共轴与主轮轴平行，轴心相对 F 法向偏置 24 mm。','红色壳体为占用包络。两台定子背靠背、各自输出；中间的横桥为承力路径示意。']);save(im,'04_公共输出轴端视')
im=page(5,'左足 · 足踝并联传力与支承','斜视显示两条定长杆、曲柄、足板眼心与 Pitch / I / Roll 支承链。')
local=[k for k in lk if k.split('.')[-1].startswith(('N','clamp','bridge')) or k.split('.')[-1] in ('footplate','sole_pedestal','carrier','Roll_axis','Pitch_axis','wheel','hub','CPE','CPE_other')]
RR=projection([.77,.64,0],[-.10,.12,1]);cc=np.mean([geo['F'],geo['E']],axis=0)@RR
v,px,_=pane((1204,750),local,RR,[cc[0],cc[1],390,385]);im.paste(v,(38,170));d=ImageDraw.Draw(im)
pointer(d,(38,170),px(geo['U'][0]),'曲柄眼 U₁',920,276);pointer(d,(38,170),px(geo['V'][1]),'足板眼 V₂',110,810)
footer(im,['同一足两条传力链分别从 O₁/O₂ 经曲柄眼 U₁/U₂ 与定长杆接到足板眼 V₁/V₂。','曲柄名义半径 24 mm，原始初相 135°，杆眼心距 315.706431 mm。','Pitch → 中间架 I → Roll → 足板；有向偏置 14 mm。实际杆端首碰、强度及装拆待证。']);save(im,'05_足踝传力局部')
print('five sheets written')