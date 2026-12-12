"""Report curves and reversible geometry for validated N0372 subpaths."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw, ImageFont

import paraxis_contact_connection as c
import paraxis_staged_paths as p
import paraxis_staged_foot as s
import paraxis_wheel_compliance as w


plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'axes.unicode_minus':False})
STAGES=[
    ('左脚卸载','397mm_OC_同落点卸载.csv'),('左脚抬起和辅助轮接地','397mm_左脚离地到辅助轮.csv'),
    ('右轮零载首触','397mm_右主轮首触.csv'),('右脚卸载','397mm_异相参考_右脚零载卸载.csv'),
    ('右辅助轮接地','397mm_双轮至四点轮式_39mm.csv')]


def read(name):
    with (s.OUT/name).open(encoding='utf-8-sig') as fs:
        return list(csv.DictReader(fs))


def col(x,key):
    return np.array([float(q[key]) if q[key] else np.nan for q in x])


def initial():
    base,sole,cx=p.config(397)
    prep=w.path_geometry(p.d,p.specs[397],81)
    seq=[]
    for j,x in enumerate(prep):
        mode=('E','E') if j!=len(prep)-1 else ('EW','E')
        res=c.point(x['q'],x['body_height'],x['pitch'],base,sole,cx,mode,normal={(0,1):0.})
        if res:
            seq.append(res)
    assert len(seq)==len(prep)
    q,z,pi,_,mode=seq[-1]
    for load in np.linspace(0,29.43,25)[1:]:
        seq.append(c.point(q,z,pi,base,sole,cx,mode,normal={(0,1):load}))
    assert all(seq)
    rows=c.serialize(seq)
    s.m.r2.csv_rows(s.OUT/'397mm_错步站姿到首轮承载.csv',rows)
    return read('397mm_错步站姿到首轮承载.csv')


def curves(traces):
    fig,ax=plt.subplots(3,2,figsize=(13,10),layout='constrained',dpi=150,sharex=True)
    continuity=s.OUT/'397mm_法向交接连续分配.csv'
    loads=read(continuity.name) if continuity.is_file() else []
    cursor=0
    for i,(tag,rows) in enumerate(traces):
        x=i+np.linspace(0.,1.,len(rows))
        ax[0,0].plot(x,col(rows,'O_mm'),c='#243b6b')
        for j,(name,clr) in enumerate(zip(('L','R'),('#156078','#af542d'))):
            other=('#439875','#a5804e')[j]
            use=loads[cursor:cursor+len(rows)]
            for key,letter,label,style,color in (('foot','E','足底','-',clr),('wheel','W','主轮','--',clr),
                                                  ('aux','A','辅助轮',':',other)):
                ordinate=col(use,name+letter+'_N') if len(use)==len(rows) else col(rows,name+'_'+key+'_N')
                ax[0,1].plot(x,ordinate,c=color,ls=style,label=name+' '+label if i==0 else None)
            ax[1,0].plot(x,col(rows,name+'_foot_gap_mm'),c=clr,label=name if i==0 else None)
            ax[1,1].plot(x,col(rows,name+'_reaction_Nm'),c=clr,label=name if i==0 else None)
        mx=np.stack([abs(col(rows,'M'+str(i+1)+'_Nm')) for i in range(8)]).max(axis=0)
        ax[2,0].plot(x,mx,c='#445d60',label='关节峰值' if i==0 else None)
        ax[2,0].plot(x,col(rows,'friction_use')*10,c='#987026',label='摩擦利用率 ×10' if i==0 else None)
        ax[2,1].plot(x,col(rows,'min_CoP_mm'),c='#374f76')
        cursor+=len(rows)
    txt=['O 离地高度（mm）','各接触点法向载荷（N）','脚掌最低点净空（mm）','收纳约束力矩（N·m）',
         '最大关节负载及摩擦','负载足底最小 CoP 裕量（mm）']
    for a,label in zip(ax.flat,txt):
        a.set_ylabel(label);a.grid(alpha=.21)
        for x in range(1,len(traces)):a.axvline(x,c='#9aabad',lw=.6)
        if a is not ax[0,0] and a is not ax[2,1]:
            a.legend(fontsize=7,ncols=2,loc='best')
    for a in ax[2]:a.set_xticks(np.arange(len(traces))+.5,[x[0] for x in traces],rotation=28,fontsize=8)
    ax[1,0].axhline(20,color='#668579',ls='--',lw=.85)
    ax[1,0].axhline(39,color='#668579',ls=':',lw=.85)
    fig.suptitle('N0372 · 从 800 mm 错步站姿开始的已连接阶段')
    fig.savefig(s.OUT/'397mm_阶段接触力与姿态.png',facecolor='white')
    plt.close(fig)


def stow_plot():
    fig,ax=plt.subplots(2,2,figsize=(11,7.5),layout='constrained',dpi=155)
    for i,h in enumerate((397,450)):
        rows=read(f'{h}mm_收纳约束边界.csv')
        for target,clr in ((20,'#19748a'),(39,'#b34f33')):
            r=[a for a in rows if a['mode']=='limit' and abs(float(a['desired_mm'])-target)<1e-6]
            ax[0,i].plot(col(r,'ground_height_O_mm'),col(r,'world_L_deg'),color=clr,label=f'{target} mm')
            ax[1,i].plot(col(r,'ground_height_O_mm'),abs(col(r,'stop_Nm')),color=clr,label=f'{target} mm')
        ax[0,i].set(title=f'{h} mm 交接所用足底',ylabel='允许的世界仰角（°）')
        ax[1,i].set(ylabel='约束反力矩（N·m）',xlabel='假设终点腿形时的 O 高（mm）')
    for a in ax.flat:
        a.axvline(450,c='#808384',ls=':',lw=1);a.grid(alpha=.22);a.legend()
    fig.suptitle('收纳角度上限与原预紧扭簧约束反力 · 假设脚掌质心偏置')
    fig.savefig(s.OUT/'收纳约束边界.png',facecolor='white')
    plt.close(fig)


def animation(traces,output=None,title='N0372'):
    font=ImageFont.truetype('C:/Windows/Fonts/msyh.ttc',22)
    small=ImageFont.truetype('C:/Windows/Fonts/msyh.ttc',15)
    rows=[(tag,row) for tag,data in traces for row in data[::max(1,len(data)//18)]]
    soles=(.09,.09)
    captions=[('正向',rows),('逆向',list(reversed(rows)))]
    frames=[]
    for direction,items in captions:
        for tag,row in items:
            q=s.m.orientations(np.deg2rad([[float(row[key]) for key in (f'q_{leg}1',f'q_{leg}2')] for leg in ('L','R')]))
            hh=float(row['O_mm'])/1000
            xyz=s.m.positions(p.d,q,np.deg2rad(float(row['pitch_deg'])),0.)[0]+[0.,0.,hh]
            frame=Image.new('RGB',(890,540),'white')
            chart=ImageDraw.Draw(frame)
            chart.text((25,19),f'{title} · {direction}已连接区间 · {tag}',font=font,fill='#273649')
            chart.text((25,52),f'O {hh*1000:.0f} mm  |  绿色接触点承重  |  机身横向以侧视重叠表示',font=small,fill='#273649')
            fn=lambda pp:(425+float(pp[0])*605,500-float(pp[2])*455)
            chart.line([(34,500),(850,500)],fill='#9ba9ab',width=2)
            for j,leg in enumerate(('L','R')):
                a,b,cp,e,ww,aa=xyz[j]
                shade=('#237e8b','#a84c37')[j]
                for r,t in ((np.array([0.,0.,hh]),a),(np.array([0.,0.,hh]),b),(b,cp),(a,e),(a,aa)):
                    chart.line([fn(r),fn(t)],fill=shade,width=4)
                for label,pt,radius in (('wheel',ww,p.d.radius),('aux',aa,p.d.aux_radius)):
                    x,y=fn(pt); color='#178049' if float(row[f'{leg}_{label}_N'])>.01 else shade
                    chart.ellipse((x-605*radius,y-455*radius,x+605*radius,y+455*radius),outline=color,width=3)
                angle=np.deg2rad(float(row[f'pose_{leg}_deg']))
                vec=np.array([np.cos(angle),0.,np.sin(angle)])
                z=np.array([np.sin(angle),0.,-np.cos(angle)])
                start=e-soles[0]*vec+.05*z; end=e+soles[1]*vec+.05*z
                chart.line([fn(start),fn(end)],fill='#178049' if float(row[f'{leg}_foot_N'])>.01 else shade,width=6)
            frames.append(frame)
    frames[0].save(output or s.OUT/'397mm_已连接区间正逆回放.gif',save_all=True,append_images=frames[1:],duration=85,loop=0)


def main():
    traces=[('错步至首轮承载',initial())]
    for label,name in STAGES:
        if not (s.OUT/name).is_file():
            if name.endswith('_39mm.csv') and (s.OUT/name.replace('_39mm','_20mm')).exists():
                name=name.replace('_39mm','_20mm')
            else:
                break
        traces.append((label,read(name)))
    curves(traces)
    stow_plot()
    animation(traces)


if __name__=='__main__':
    main()
