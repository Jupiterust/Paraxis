"""Render registered native tessellations at the measured configuration transforms."""
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from numba import njit
import json
c=Path(__file__).resolve().parent
b=next(c.parent.glob('B_*'))
load=lambda p:json.loads(p.read_text(encoding='utf-8-sig'))
inst=load(b/'B_最终原生显示及质量索引.json')['components']
target=load(c/'C_逐配置数学回测目标.json')
geom={k:np.fromfile(b/'B_原生显示网格'/(r['part']+'.f32'),dtype='<f4').reshape(-1,3,3)*1000 for k,r in inst.items()}
def unit(a):return np.asarray(a)/np.linalg.norm(a)
def colour(key):
    k=key.split('.')[-1]
    if '_case' in k or k.startswith('M'):return [182,71,52]
    if '_rod' in k or 'eye' in k:return [47,126,97]
    if k in ('wheel','aux_wheel'):return [65,72,83]
    if k=='footplate':return [216,156,46]
    if k in ('OC','OD','CPE','CPE_other','DP'):return [89,149,184]
    return [150,165,177]
@njit
def fill(rgb,depth,tri,col):
    h,w=depth.shape
    for j in range(len(tri)):
        a,bb,d=tri[j];dx=bb[0]-a[0];dy=bb[1]-a[1];ex=d[0]-a[0];ey=d[1]-a[1]
        den=dx*ey-dy*ex
        if abs(den)<1e-10:continue
        for y in range(max(0,int(np.floor(min(a[1],bb[1],d[1])))),min(h,int(np.ceil(max(a[1],bb[1],d[1])))+1)):
            for x in range(max(0,int(np.floor(min(a[0],bb[0],d[0])))),min(w,int(np.ceil(max(a[0],bb[0],d[0])))+1)):
                t=((x+.5-a[0])*ey-(y+.5-a[1])*ex)/den
                u=(dx*(y+.5-a[1])-dy*(x+.5-a[0]))/den
                if t<0 or u<0 or t+u>1:continue
                z=a[2]+t*(bb[2]-a[2])+u*(d[2]-a[2])
                if z>depth[y,x]:
                    depth[y,x]=z
                    for i in range(3):rgb[y,x,i]=col[j,i]
def font(n):return ImageFont.truetype('C:/Windows/Fonts/msyh.ttc',n)
def draw_panel(img,box,name,data):
    x0,y0,w,h=box;d=ImageDraw.Draw(img)
    ex=unit([.92,.42,0]);ey=np.array([0.,0.,1.]);projection=np.array([ex,ey,np.cross(ex,ey)]).T
    tris={}
    for role,v in data.items():
        t=np.asarray(v['T'],float)
        tris[role]=(geom[role]@t[:9].reshape(3,3)+1000*t[9:12])@projection
    points=np.concatenate(list(tris.values())).reshape(-1,3)
    cx=(points[:,0].max()+points[:,0].min())/2
    # A single scale keeps the stance and wheel heights comparable across panels.
    scale=min((h-65)/900,(w-25)/940);base_y=h-34
    rgb=np.full((h,w,3),250,np.uint8);depth=np.full((h,w),-np.inf)
    for role,v in tris.items():
        normal=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]);normal=normal/np.maximum(np.linalg.norm(normal,axis=1,keepdims=True),1e-15)
        shade=(.60+.37*np.abs(normal@unit([-.32,.62,.82])))[:,None]
        pix=np.stack([w/2+scale*(v[...,0]-cx),base_y-scale*v[...,1],v[...,2]],axis=-1)
        fill(rgb,depth,pix,np.clip(shade*np.asarray(colour(role)),0,255).astype('uint8'))
    img.paste(Image.fromarray(rgb),(x0,y0));d.line((x0+8,y0+base_y+1,x0+w-8,y0+base_y+1),fill='#7e8d96')
    d.text((x0+10,y0+3),name,font=font(23),fill='#153248')
    caption=target[name]['contact'];d.text((x0+10,y0+h-29),caption,font=font(15),fill='#2b4c61')
cases=[k for k in target if k!='E0' and (c/f'C_逐实例实测_{k}.json').exists()]
if not cases:raise SystemExit('no native configuration readback')
for k in cases: assert len(load(c/f'C_逐实例实测_{k}.json'))==113
w,h=460,355
im=Image.new('RGB',(w*2+48, ((len(cases)+1)//2)*h+120),'white');d=ImageDraw.Draw(im)
d.text((18,7),'O7P7–N16  |  归档定姿的原生装配回读',font=font(34),fill='#183444')
d.text((20,59),'按相同比例投影。接触和载荷标签取自各自数学源，图像用于辨认姿态。',font=font(19),fill='#476274')
for i,k in enumerate(cases):draw_panel(im,(16+(i%2)*(w+9),100+(i//2)*h,w,h-4),k,load(c/f'C_逐实例实测_{k}.json'))
im.save(c/'C_负责人姿态总览.png')
