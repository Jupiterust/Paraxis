"""Export time-series data and illustrate contact-tested paths in both directions."""

import csv
import json

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw, ImageFont

import paraxis_contact_model as m
import paraxis_contact_paths as p


PALETTE=('#126778','#af4231','#4169a4','#96813d','#646c97','#477147')
TOUCH=['LE','LW','LA','RE','RW','RA']
MOTORS=['L1a','L1b','L2a','L2b','R1a','R1b','R2a','R2b']
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'axes.unicode_minus':False})


def tidy(array):
    return [float(x) if np.isfinite(x) else '' for x in np.asarray(array).reshape(-1)]


def export(name,data):
    path=m.OUT/f'{name}_第三轮逐帧.csv'
    t=np.linspace(0,p.SECONDS,len(data['height']))
    heads=['t_s','O离地_mm','机身俯仰_deg','机身横滚_deg','机身前移_mm','机身侧移_mm',
           '质心前向相对O_mm','质心侧向相对O_mm','质心离地_mm','几何支撑裕量_mm','力平衡通过']
    heads += [f'{j}_离地_mm' for j in TOUCH]
    heads += [f'{j}_接触有效' for j in TOUCH]
    heads += [f'{j}_F{k}_N' for j in TOUCH for k in 'xyz']
    heads += [f'{j}_摩擦余量_N' for j in TOUCH]
    heads += [f'{j}_力矩_Nm' for j in MOTORS]
    heads += [f'{j}_关节输出rpm' for j in MOTORS]
    heads += [f'{j}_电机侧rpm' for j in MOTORS]
    heads += [f'{j}_相对CAD相位_deg' for j in MOTORS]
    rows=[]
    for i,time in enumerate(t):
        h=data['height'][i]
        c=data['com'][i]+[0.,0.,h]
        torq=data['torque'][i]
        valid=np.isfinite(torq).all()
        rows.append([time,h*1000,*np.rad2deg(data['posture'][i]),*tidy(data['body_xy'][i]*1000),
                    *tidy(c*1000),data['margin'][i]*1000,int(valid),
                    *tidy(data['gaps'][i]*1000),*tidy(data['gaps'][i]<=m.GAP_TOL),
                    *tidy(data['force'][i]),*tidy(data['friction_margin'][i]),
                    *tidy(torq),*tidy(data['rpm'][i]),*tidy(data['rpm'][i]*15),*tidy(data['dq'][i])])
    with path.open('w',encoding='utf-8-sig',newline='') as out:
        writer=csv.writer(out); writer.writerow(heads); writer.writerows(rows)


def plot(name,data,d,kind=''):
    t=np.linspace(0,p.SECONDS,len(data['height']))
    f,ax=plt.subplots(3,2,figsize=(12,10),dpi=155,layout='constrained',sharex=True)
    touched=(data['gaps']<=m.GAP_TOL).reshape(-1,6)
    gaps=data['gaps'].reshape(-1,6)*1000
    forces=data['force'].reshape(-1,6,3)
    fr=data['friction_margin'].reshape(-1,6)
    good=np.isfinite(data['torque']).all(axis=1)
    for a in ax.flat:
        a.fill_between(t,0,1,where=~good,color='#f1462a',alpha=.08,transform=a.get_xaxis_transform())
        a.grid(alpha=.19)
    for j,style in enumerate(TOUCH):
        ax[0,0].plot(t,gaps[:,j],color=PALETTE[j],label=style)
        ax[1,1].plot(t,forces[:,j,2],'.',color=PALETTE[j],label=style)
        ax[1,1].plot(t,np.linalg.norm(forces[:,j,:2],axis=-1),'x',color=PALETTE[j],markersize=3)
        ax[2,1].plot(t,fr[:,j],'.',color=PALETTE[j])
    ax[0,0].set(ylabel='离地（mm）',title='足底 E、主轮 W、辅助轮 A')
    ax[0,0].legend(ncol=3,fontsize=7)
    ax[0,1].plot(t,data['margin']*1000,label='自由脚掌几何支撑裕量',c='#126778')
    ax[0,1].plot(t,data['height']*1000,label='O 离地高度',c='#777a40')
    ax[0,1].axhline(0,c='#151b1e',lw=.8)
    ax[0,1].set(ylabel='mm',title='高度与支撑裕量')
    second=ax[0,1].twinx()
    second.plot(t,np.rad2deg(data['posture'][:,0]),'--',c='#4d68b9',label='俯仰')
    second.plot(t,np.rad2deg(data['posture'][:,1]),':',c='#b35376',label='横滚')
    second.set_ylabel('机身角度（°）')
    ax[0,1].legend(loc='lower left',fontsize=7)
    second.legend(loc='lower right',fontsize=7)
    for j,style in enumerate(MOTORS):
        color=PALETTE[j%len(PALETTE)]
        ax[1,0].plot(t,data['torque'][:,j],'.',color=color,label=style)
        ax[2,0].plot(t,data['rpm'][:,j],color=color,label=style,lw=1.1)
    for lim in (-m.RATED,m.RATED):
        ax[1,0].axhline(lim,c='#af4231',ls='--',lw=.9)
    ax[1,0].set(ylabel='N·m',title='八台电机力矩，空白表示平衡无解')
    ax[1,1].set(ylabel='N',title='各接触力，圆点为法向，叉号为切向幅值')
    ax[2,0].set(ylabel='输出 RPM',xlabel='单程时间（s）',title='八台电机输出转速')
    ax[2,0].legend(ncol=4,fontsize=7)
    ax[2,1].set(ylabel='μNz−|Ft|（N）',xlabel='单程时间（s）',title='实际接触点的摩擦裕量')
    clean=fr[np.isfinite(fr)]
    if len(clean) and np.ptp(clean)<.1:
        centre=float(clean.mean())
        ax[2,1].set_ylim(centre-.5,centre+.5)
    ax[2,1].ticklabel_format(axis='y',useOffset=False,style='plain')
    f.suptitle(f'{name} · 15 kg · 双辅助轮 · 自由脚掌 · 红底为力平衡失败{kind}')
    f.savefig(m.OUT/f'{name}_第三轮接触力与电机曲线.png',facecolor='white')
    plt.close(f)


def animation(name,d,data):
    fnt=ImageFont.truetype("C:/Windows/Fonts/msyh.ttc",20)
    small=ImageFont.truetype("C:/Windows/Fonts/msyh.ttc",14)
    frames=[]
    n=len(data['height'])
    path=np.r_[np.arange(0,n,3),n-1,np.arange(n-1,0,-3),0]
    pal=[('#227b86','#61c2c2'),('#a64e32','#e3a387')]
    for index,i in enumerate(path):
        h=data['height'][i]; pos=data['xyz'][i]+[0.,0.,h]; com=data['com'][i]+[0.,0.,h]
        hip=data['hips'][i]+[0.,0.,h]
        gap=data['gaps'][i]
        valid=np.all(np.isfinite(data['torque'][i]))
        canvas=Image.new('RGB',(970,544),'white')
        pen=ImageDraw.Draw(canvas)
        pen.text((26,14),f'{name}｜{"正向" if index<len(path)//2 else "逆向"}几何回放',font=fnt,fill='#253646')
        pen.text((26,49),('力平衡可解' if valid else '力平衡失败 · 该姿态不可作为可执行路径'),font=small,
                 fill='#08744a' if valid else '#b13724')
        pen.text((26,73),f'O 离地 {1000*h:.0f} mm   俯仰 {np.rad2deg(data["posture"][i,0]):+.1f}°   横滚 {np.rad2deg(data["posture"][i,1]):+.1f}°',font=small,fill='#253646')
        pside=lambda q:(350+q[0]*525,499-q[2]*430)
        ptop=lambda q:(815+q[0]*235,294-q[1]*460)
        pen.line([(24,499),(666,499)],fill='#899399',width=2)
        pen.rectangle((704,148,948,439),outline='#d5dce2')
        pen.text((732,119),'俯视：绿色为实际接地',font=small,fill='#253646')
        for leg in (0,1):
            c,dd,j,e,w,a=pos[leg]
            color,fill=pal[leg]
            for start,end in ((hip[leg],c),(hip[leg],dd),(c,e),(dd,j),(c,a)):
                pen.line([pside(start),pside(end)],fill=color,width=4)
            for point,radius,j in ((w,d.radius,1),(a,d.aux_radius,2)):
                x,y=pside(point); eclr='#167548' if gap[leg,j]<m.GAP_TOL else color
                pen.ellipse((x-radius*525,y-radius*430,x+radius*525,y+radius*430),outline=eclr,width=3)
            xe,ye=pside(e-[0,0,.05])
            pen.line((xe-33,ye,xe+33,ye),fill='#167548' if gap[leg,0]<m.GAP_TOL else color,width=4)
            for j,pt in enumerate((e,w,a)):
                x,y=ptop(pt); active=gap[leg,j]<=m.GAP_TOL
                if 707<x<944 and 151<y<436:
                    pen.ellipse((x-6,y-6,x+6,y+6),fill='#167548' if active else '#d2d9dc')
                    pen.text((x+5,y-13),TOUCH[leg*3+j],font=small,fill='#253646')
        for project in (pside,ptop):
            x,y=project(com); pen.ellipse((x-6,y-6,x+6,y+6),fill='#cd812c')
        pen.rectangle((30,519,650,524),fill='#e4e8e9')
        pen.rectangle((30,519,30+int(620*i/(n-1)),524),fill='#397888')
        frames.append(canvas)
    frames[0].save(m.OUT/f'{name}_第三轮正逆切换.gif',save_all=True,append_images=frames[1:],
                   duration=92,loop=0,optimize=False)


def main():
    prefixes=json.loads((m.OUT/'第三轮_双脚固定前段.json').read_text('utf-8'))
    for name,d in p.read_designs().items():
        path=m.OUT/f'{name}_best_trial.npz'
        if path.is_file():
            with np.load(path) as state:
                export(name,state)
                plot(name,state,d)
                if name in ('N0524','N0372'):
                    animation(name,d,state)
        if name in ('N0524','N0372'):
            options=prefixes[name]['paths']
            selected=min(options,key=lambda option:option['data'][-1]['h'])
            posture=np.array([[i['pitch'],i['roll']] for i in selected['data']])
            q=np.array([i['q'] for i in selected['data']])
            series, rpm, _ = p.evaluate(d,15.,
                                        [(qi,a,b) for qi,(a,b) in zip(q,posture)])
            curves={key:np.array([s[key] for s in series]) for key in ('height','gaps','xyz','com','force',
                        'torque','friction_margin','margin','body_xy','dq','hips')}
            curves.update(posture=posture,rpm=rpm)
            export(f'{name}_双脚前段',curves)
            plot(f'{name}_双脚前段',curves,d,' · 双脚固定靠近阶段')
    print('Exported contacts, eight-motor curves and two-way diagnostic animations.')


if __name__=='__main__':
    main()
