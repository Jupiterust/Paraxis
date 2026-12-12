"""Render the verified scheme B designs, contact sequence, and actuator ranges."""

import csv
import json

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle
import numpy as np
from PIL import Image, ImageDraw, ImageFont

import search_footwheel as k
import search_footwheel_b as b


PALETTE = ['#1f77b4','#d6671f','#187063','#8051a0','#a23549']
FONT = font_manager.findfont('Microsoft YaHei')
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'axes.unicode_minus':False})


def family_plot(global_data, meta, refinement):
    fig,axes=plt.subplots(2,2,figsize=(11,7.7),dpi=160,layout='constrained')
    status=np.load(b.OUT/'全局直连路径标记.npy')
    rows=global_data[status]; size=7
    points=axes[0,0].scatter(rows[:,0],rows[:,1],c=rows[:,15],s=size,alpha=.65,cmap='viridis_r',vmin=10,vmax=60)
    axes[0,0].set(xlabel='OC（mm）',ylabel='OD（mm）',title='杆长分布 · 可直连切换的全局样本')
    fig.colorbar(points,ax=axes[0,0],label='所需对称方位窗半宽（°）')
    sc=axes[0,1].scatter(rows[:,6],rows[:,7],c=rows[:,0],s=size,alpha=.6,cmap='plasma')
    axes[0,1].set(xlabel='主轮安装比例 CW / CE',ylabel='轮式 O 离地（mm）',title='主轮位置、轮式高度和 OC')
    fig.colorbar(sc,ax=axes[0,1],label='OC（mm）')
    sc=axes[1,0].scatter(rows[:,16],rows[:,17]*100,c=abs(rows[:,8]),s=size,alpha=.6,cmap='cividis')
    axes[1,0].set(xlabel='主轮与辅助轮接地时的纵向裕量（mm）',ylabel='两主轮合计载荷比例（%）',title='轮式静态几何与 CPE 倾角')
    fig.colorbar(sc,ax=axes[1,0],label='CPE 对水平的绝对角度（°）')
    totals=np.asarray(meta['counts']); local=np.sum([np.asarray(l['counts']) for l in refinement['local']],axis=0)
    ix=np.arange(4)
    axes[1,1].bar(ix-.19,totals[:,-1],width=.38,color='#537993',label='全局端点与行走筛选')
    axes[1,1].bar(ix+.19,local[:,-1],width=.38,color='#81bda8',label='局部加密端点与行走筛选')
    axes[1,1].set(yscale='log',xticks=ix,xticklabels=[f'±{w}°' for w in k.WIDTHS],
                  ylabel='通过样本记录数',title='方位窗对可行域的影响')
    for xpos,val in zip(ix-.19,totals[:,-1]): axes[1,1].text(xpos,val*1.23,str(val),ha='center',fontsize=7)
    for xpos,val in zip(ix+.19,local[:,-1]): axes[1,1].text(xpos,val*1.15,str(val),ha='center',fontsize=7)
    axes[1,1].legend(fontsize=8,loc='lower right')
    for ax in axes.flat: ax.grid(alpha=.2)
    fig.suptitle('Paraxis 方案 B · 第一轮联合几何搜索',fontsize=15)
    fig.savefig(b.OUT/'方案B_可行域与行程窗.png',facecolor='white'); plt.close(fig)


def pose_values(r,ev,i):
    h=ev['H'][i]; y=np.array([0,h]); c,d,p,e,w=(v[i]+y for v in ev['world'])
    return h,c,d,p,e,w,ev['caster'][i]+y


def draw_pose(ax,r,ev,i):
    h,c,d,p,e,w,a=pose_values(r,ev,i); o=np.array([0,h])
    ax.axhline(0,color='#64748b',lw=1)
    ax.plot((0,0),(0,h),':',color='#8f9bab',lw=.7)
    ax.add_patch(Circle(o,k.MOTOR_RADIUS,facecolor='#e2e8f0',edgecolor='#8294a8',lw=.8))
    for start,end,color in ((o,c,'#245c9e'),(o,d,'#d66c33'),(c,e,'#147d70'),(d,p,'#86663c'),(c,a,'#7b5495')):
        ax.plot(*np.array((start,end)).T,lw=1.5,color=color)
    for center,radius,edge,fill in ((w,r[5],'#214f76','#e0effa'),(a,r[11],'#74488c','#f2e7f7'),
                                    (e,k.FOOT_RADIUS,'#567c62','#dbefe1')):
        ax.add_patch(Circle(center,radius,facecolor=fill,edgecolor=edge,alpha=.8,lw=.9))
    for label,point in zip('OCDPEWA',(o,c,d,p,e,w,a)):
        ax.scatter(*point,s=7,c='#223039',zorder=5)
        ax.annotate(label,point,xytext=(3,2),textcoords='offset points',fontsize=7,zorder=6)
    ax.set_aspect('equal'); ax.set(xlim=(-665,755),ylim=(-20,900)); ax.set_xticks([-500,0,500]); ax.set_yticks([0,450,800]);
    ax.tick_params(labelsize=7); ax.grid(alpha=.15)


def gallery(candidates, trajectories):
    fig,axes=plt.subplots(len(candidates),3,figsize=(11.5,14.2),dpi=150,layout='constrained')
    for row,(candidate,ev) in enumerate(zip(candidates,trajectories)):
        params=np.array(candidate['parameters'])
        indices=[0,int(np.flatnonzero(ev['H_w']>=ev['H_e']-1e-8)[0]),len(ev['t'])-1]
        for col,i in enumerate(indices):
            ax=axes[row,col]; draw_pose(ax,params,ev,i)
            ax.set_title(f"{candidate['name'].split('_')[0]} · {('足式站立','主轮初接地','轮式终点')[col]}",fontsize=9)
    fig.supxlabel('相对 O 的前后坐标（mm）'); fig.supylabel('世界离地高度（mm）')
    fig.suptitle('方案 B · 各候选的站立、切换和轮式姿态')
    fig.savefig(b.OUT/'方案B_候选三姿态.png',facecolor='white'); plt.close(fig)


def curves(candidates, trajectories):
    fig,axes=plt.subplots(3,1,figsize=(9.8,8.2),dpi=165,layout='constrained',sharex=True)
    for color,data,ev in zip(PALETTE,candidates,trajectories):
        t=ev['t']*100; phi=ev['gamma']-k.BASE_ANGLES
        name=data['name'].split('_')[0]
        axes[0].plot(t,phi[:,0],color=color,label=name)
        axes[1].plot(t,phi[:,1],color=color,label=name)
        axes[2].plot(t,ev['H'],color=color)
        idx=int(np.flatnonzero(ev['H_w']>=ev['H_e']-1e-8)[0])
        axes[2].scatter(t[idx],ev['H'][idx],c=color,s=20)
    for ax in axes[:2]:
        for h in (-20,20): ax.axhline(h,ls='--',lw=.8,color='#475569')
    axes[0].set(ylabel='第一组 Δγ（°）',title='每组两个主动轴的同步增量 · 相对既有零位')
    axes[1].set_ylabel('第二组 Δγ（°）')
    axes[2].set(ylabel='O 离地（mm）',xlabel='归一化前向切换进度（%）',title='圆点标记主轮初接地')
    axes[0].legend(ncol=len(candidates),fontsize=9); [ax.grid(alpha=.2) for ax in axes]
    fig.savefig(b.OUT/'方案B_主动角与接触.png',facecolor='white');plt.close(fig)


def animate(candidates, trajectories):
    selected=[i for i,c in enumerate(candidates) if c['name'].startswith(('B3','B5'))]
    frames=[]; w,h=1080,545
    title=ImageFont.truetype(FONT,20); body=ImageFont.truetype(FONT,15); small=ImageFont.truetype(FONT,12)
    n=len(trajectories[0]['t']); forward=np.linspace(0,n-1,55).astype(int)
    for fi in np.r_[[0]*3,forward,[n-1]*5,forward[::-1],[0]*3]:
        image=Image.new('RGB',(w,h),'#f7fafc'); draw=ImageDraw.Draw(image)
        draw.text((24,14),'Paraxis 方案 B · 固定辅助轮的往返切换',font=title,fill='#243548')
        for col,j in enumerate(selected):
            candidate=candidates[j]; ev=trajectories[j]; row=np.array(candidate['parameters'])
            y,c,d,p,e,wheel,a=pose_values(row,ev,fi); origin=np.array([0,y]); center=270+col*540
            transform=lambda q:(center+float(q[0])*.36,476-float(q[1])*.43)
            draw.rounded_rectangle((12+col*540,52,527+col*540,500),radius=12,fill='white',outline='#d7e1ea')
            draw.text((28+col*540,61),candidate['name'].replace('_',' · '),font=body,fill='#243548')
            draw.line((26+col*540,476,514+col*540,476),fill='#7e8fa3',width=2)
            draw.line((center,476,center,transform(origin)[1]),fill='#cbd5e1',width=1)
            def circle(q,r,fill,edge):
                x,z=transform(q); draw.ellipse((x-r*.36,z-r*.43,x+r*.36,z+r*.43),fill=fill,outline=edge,width=2)
            circle(origin,k.MOTOR_RADIUS,'#e2e8f0','#8294a8')
            for begin,end,color in ((origin,c,'#245c9e'),(origin,d,'#d66c33'),(c,e,'#147d70'),(d,p,'#86663c'),(c,a,'#7b5495')):
                draw.line((transform(begin),transform(end)),fill=color,width=4)
            for position,radius,fill,edge in ((wheel,row[5],'#e0effa','#214f76'),(a,row[11],'#f2e7f7','#74488c'),
                                              (e,k.FOOT_RADIUS,'#dbefe1','#567c62')):
                circle(position,radius,fill,edge)
            for lbl,position in zip('OCDPEWA',(origin,c,d,p,e,wheel,a)):
                x,z=transform(position); draw.ellipse((x-2,z-2,x+2,z+2),fill='#223039'); draw.text((x+4,z+2),lbl,font=small,fill='#223039')
            touching=' / '.join(lbl for lbl,yes in zip(('脚掌','主轮','辅助轮'),ev['contacts'][fi]) if yes)
            label=f'O 离地 {y:6.1f} mm    接地 {touching}'
            draw.text((31+col*540,505),label,font=body,fill='#243548')
        frames.append(image)
    frames[0].save(b.OUT/'方案B_往返切换.gif',save_all=True,append_images=frames[1:],duration=75,loop=0,optimize=True)


def walking_range(row, window):
    x=np.arange(0,401,dtype=float); limits=[]
    for direction in (-1,1):
        p=np.broadcast_to(row[:13],(len(x),13))
        pose,ok=k.inverse(p[:,:10],np.column_stack((x*direction,np.full(len(x),-750))))
        ev=b.evaluate(p,pose,0)
        g=np.stack((k.azimuth(pose[0]),k.azimuth(pose[1])),axis=-1)
        valid=ok&(ev['min_clear']>=0)&(ev['wheel_gap']>0)&(ev['caster_gap']>0)&(ev['transmission']>1)&(k.arm_margin(g)<=window)
        limits.append(float(np.count_nonzero(np.cumprod(valid))-1))
    return limits


def table(candidates):
    fields=['候选','OC_mm','OD_mm','CP_mm','PD_mm','PE_mm','站立γ1_deg','站立γ2_deg','轮式O高_mm',
            '主轮直径_mm','CW_CE','辅助轮直径_mm','辅助组件沿CE偏置_mm','辅助组件法向偏置_mm',
            '支撑前距_mm','支撑后距_mm','纵向裕量_mm','主轮载荷分数','正中单辅助轮距边缘_T400_mm',
            '轮式CPE倾角_deg','机身俯仰_deg','脚掌间隙_mm','输出角窗_deg','第一组最大基准偏移_deg','第二组最大基准偏移_deg',
            '站立后移_mm','站立前移_mm','足式行程使用角窗_deg','全路径最小投影净距_mm','最小传动角_deg','速度需求_rad每m',
            '站立E100N一组_Nm','站立E100N二组_Nm','轮式W100N一组_Nm','轮式W100N二组_Nm',
            '刚性辅助轮换接时悬空_mm','脚掌单独支撑段最大O-E水平偏距_mm','辅助轮下移后最小纵向裕量_mm']
    with (b.OUT/'方案B_候选对比.csv').open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.writer(stream); writer.writerow(fields)
        for item in candidates:
            r=np.array(item['parameters']); use=next(w for w in k.WIDTHS if w>=item['true_angle_window_need_deg'])
            wheelbase=abs(r[20]-r[21]); margin_side=200*abs(r[21])/np.hypot(wheelbase,200)
            need=np.abs(np.asarray(item['gamma_absolute_range_deg'])-k.BASE_ANGLES[:,None]).max(axis=1)
            writer.writerow([item['name'],*(f'{v:.6f}' for v in (*item['lengths_mm'],*r[2:4],r[7],2*r[5],r[6],
              2*r[11],r[10],r[12],r[20],r[21],r[16],r[17],min(margin_side,abs(r[20])),r[8],r[9],r[18],
              item['true_angle_window_need_deg'],*need,*walking_range(r,use),use,item['min_projected_gap_mm'],
              item['min_transmission_deg'],item['max_inverse_velocity_rad_per_m'],*item['stand_E_100N_foot_torque_Nm'],
              *item['wheel_W_100N_support_torque_Nm'],item['caster_clearance_at_main_transfer_mm'],
              item['foot_only_max_sagittal_offset_mm'],item['adjusted_wheel_phase_min_support_margin_mm']))])


def main():
    global_data=np.load(b.OUT/'全局候选.npy')
    meta=json.loads((b.OUT/'全局搜索统计.json').read_text('utf-8'))
    study=json.loads((b.OUT/'方案B_候选与细化统计.json').read_text('utf-8'))
    candidates=study['candidates']
    trajectories=[b.route(np.array(item['parameters']),1201) for item in candidates]
    assert all(ev['valid'] for ev in trajectories)
    family_plot(global_data,meta,study)
    gallery(candidates,trajectories)
    curves(candidates,trajectories)
    table(candidates)
    animate(candidates,trajectories)
    print('Figures, candidate table, and reversible transition GIF written.')


if __name__=='__main__':
    main()
