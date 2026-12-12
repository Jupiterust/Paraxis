"""Assess sagittal first-contact barriers, caster layout and quasi-static support."""

import json

import numpy as np
from scipy.ndimage import minimum_filter
from scipy.spatial import ConvexHull

import optimize_footwheel_b2 as g
import search_footwheel as k
import search_footwheel_b as b
from refine_footwheel_b import matrices
from screen_planar_stance import cross, intersect_from_origin, norm


FOOT_DIMS = (50, 90, 130)
TRACK = 400.
SOLE_WIDTH = 100.
MASS = 20.
WHEEL_MASS = 1.
AUX_MASS = .25
SIDE_TRANSFER = 100.
FOOT_SEPARATION = 200.


def toe_heading(row, style):
    ce = k.constants(row[:10])[0]
    if style == 'W':
        coefficient = np.array([0., (1-row[6])*ce])
        target = 50.-row[5]
    elif style == 'A':
        coefficient = np.array([row[12], row[10]-ce])
        target = row[11]-50.
    else:
        coefficient = np.array([row[12], row[10]-row[6]*ce])
        target = row[11]-row[5]
    length = norm(coefficient)
    if abs(target)>=length:
        return []
    projected = target*coefficient/length**2
    off = np.array([-coefficient[1],coefficient[0]])/length*np.sqrt(1-(target/length)**2)
    return [projected+off,projected-off]


def driving_state(row,c,d,pose,pitch,window):
    data=b.evaluate(np.broadcast_to(row[:13],(len(c),13)),pose,pitch)
    phase=np.stack((k.azimuth(c),k.azimuth(d)),axis=1)
    valid=(k.arm_margin(phase)<=window+1e-8)&(data['min_clear']>=-1e-8)&(data['transmission']>=1)
    return valid,data,phase


def first_contact_states(row, style, hvals, pitches, window):
    """Grounded E and W or A contact by analytic circle intersections."""
    h,pitch=np.meshgrid(hvals,pitches,indexing='ij')
    h,pitch=h.ravel(),pitch.ravel()
    ce,pd,_,_,p_side=k.constants(row[:10])
    for u in toe_heading(row,style):
        z=(row[5]-h-row[6]*ce*u[1]) if style=='WA' else (50.-h-ce*u[1])
        loc=z*z<row[0]**2
        for sign_c in (-1,1):
            hh,pp=h[loc],pitch[loc]
            cw=np.column_stack((sign_c*np.sqrt(row[0]**2-z[loc]**2),z[loc]))
            c=k.rotate(cw,-pp)
            e=k.rotate(cw+ce*u,-pp)
            p=c+row[4]*(e-c)
            for sign_d in (-1,1):
                d,regular=intersect_from_origin(p,row[1],pd,sign_d)
                valid,ev,phase=driving_state(row,c,d,(c,d,p,e),pp,window)
                valid &= regular&(cross(d-c,p-c)*p_side>1e-8)
                valid &= np.abs(ev['H']-hh)<=1e-6
                first,second=('w','a') if style=='WA' else ('e',style.lower())
                valid &= abs(ev['H_'+first] - ev['H_'+second])<=1e-6
                if not valid.any():
                    continue
                w,a=ev['world'][-1],ev['caster']
                yield np.column_stack((hh,pp,ev['world'][3][:,0],w[:,0],a[:,0],
                                        ev['wheel_gap'],ev['caster_gap'],phase))[valid]


def support_interval(x_left,x_right,half_length,lateral_shift=SIDE_TRANSFER):
    # Both footprints are rectangles centered at +/- TRACK/2 with vertical sole normals.
    available=(lateral_shift+SOLE_WIDTH/2)/TRACK
    share_hi=np.clip(.5+available,0,1)
    share_lo=1-share_hi
    lo=share_hi*np.minimum(x_left,x_right)+share_lo*np.maximum(x_left,x_right)-half_length
    hi=share_hi*np.maximum(x_left,x_right)+share_lo*np.minimum(x_left,x_right)+half_length
    return lo,hi


def counterpart(row, event, window, central, foot_sep, foreaft_allowance=25., step=5, stage='two_feet'):
    """Best paired first-contact margins with any second grounded foot pose."""
    best={length: (-np.inf,None) for length in FOOT_DIMS}
    ce,pd,_,_,p_side=k.constants(row[:10])
    for idx in range(0,len(event),64):
        sub=event[idx:idx+64]
        x=np.arange(-860,861,step)
        nr,nx=len(sub),len(x)
        h,pitch,x0,xw0,xa0=(np.repeat(sub[:,j],nx) for j in range(5))
        x1=np.tile(x,nr)
        e=k.rotate(np.column_stack((x1,50-h)),-pitch)
        for c_side in (-1,1):
            c,one=intersect_from_origin(e,row[0],ce,c_side)
            p=c+row[4]*(e-c)
            for d_side in (-1,1):
                d,two=intersect_from_origin(p,row[1],pd,d_side)
                valid,ev,phase=driving_state(row,c,d,(c,d,p,e),pitch,window)
                valid &= one&two&(cross(d-c,p-c)*p_side>1e-8)&(abs(ev['H']-h)<=1e-6)
                if stage=='two_feet':
                    valid &= (abs(x0-x1)<=foot_sep+1e-8)
                if not valid.any():
                    continue
                xw1=ev['world'][-1][:,0]
                xa1=ev['caster'][:,0]
                aux_pos=np.where(central,xa0,xa0+xa1)
                xc=(WHEEL_MASS*(xw0+xw1)+AUX_MASS*aux_pos)/MASS
                for length in FOOT_DIMS:
                    if stage=='two_feet':
                        lo,hi=support_interval(x0,x1,length)
                    else:
                        # Left W point at -200. Right rectangle spans y=150..250.
                        # For |y_COM|<=100, its convex interpolation weight is 2/9..6/7.
                        left_hi=(x1+length)-xw0
                        left_lo=(x1-length)-xw0
                        lo=xw0+np.minimum(left_lo*(2/9),left_lo*(6/7))
                        hi=xw0+np.maximum(left_hi*(2/9),left_hi*(6/7))
                    # Margin with the most favorable allowed X mass shift within +/-25 mm.
                    centre=(lo+hi)/2
                    test_com=np.clip(centre,xc-foreaft_allowance,xc+foreaft_allowance)
                    margin=np.minimum(test_com-lo,hi-test_com)
                    ii=int(np.argmax(np.where(valid,margin,-np.inf)))
                    if margin[ii]>best[length][0]:
                        jj=idx+ii//nx
                        best[length]=(float(margin[ii]),[
                            float(h[ii]),float(pitch[ii]),float(x0[ii]),float(x1[ii]),float(xc[ii]),
                            float(test_com[ii]-xc[ii]),*event[jj,7:].tolist(),*phase[ii].tolist(),
                            float(xw0[ii]),float(xa0[ii])
                        ])
    return {str(key):dict(margin_mm=val[0] if np.isfinite(val[0]) else None,state=val[1]) for key,val in best.items()}


def polygon_margin(points, xy):
    pts=np.asarray(points)
    if len(pts)<3 or np.linalg.matrix_rank(pts-pts[0])<2:
        return None
    eq=ConvexHull(pts).equations
    return float(np.min(-(eq[:,:2]@xy+eq[:,2])))


def support_polygons(row,switch):
    share,xc=g.wheel_reaction(row,switch,MASS,WHEEL_MASS,AUX_MASS,True)
    xw=switch['world'][-1][-1,0]; xa=switch['caster'][-1,0]
    ground=[(xw,-TRACK/2),(xw,TRACK/2)]
    values=[]
    for central in (True,False):
        share,xc=g.wheel_reaction(row,switch,MASS,WHEEL_MASS,AUX_MASS,central)
        points=ground+([(xa,0.)] if central else [(xa,-TRACK/2),(xa,TRACK/2)])
        for y in (0,50,100):
            values.append(dict(topology='中央' if central else '独立',y_com=y,
                               margin_mm=polygon_margin(points,(xc,y)),main_share=share,
                               x_com=xc,mass_caster_kg=AUX_MASS if central else 2*AUX_MASS))
    return values


def sync_transfer(row,switch,central):
    """Contact sign and sagittal support after a kinematic downward caster adjustment."""
    h=np.maximum(switch['H_w'],switch['H_e'])
    xw=switch['world'][-1][:,0]; xa=switch['caster'][:,0]; ex=switch['world'][3][:,0]
    caster_gap=h-switch['H_a']
    i=int(np.flatnonzero(switch['H_w']>=switch['H_e']-1e-8)[0])
    xc=(2*WHEEL_MASS*xw+(1 if central else 2)*AUX_MASS*xa)/MASS
    onset={}
    for length in FOOT_DIMS:
        bad=np.flatnonzero(abs(ex[:i]-xc[:i])>length)
        onset[str(length)] = dict(first_height_mm=float(h[bad[0]]),vertical_travel_mm=float(caster_gap[bad[0]])) if len(bad) else None
    post_margin=np.minimum(xw[i:]-xc[i:],xc[i:]-xa[i:])
    return dict(at_first_wheel_mm=float(caster_gap[i]),height_first_wheel_mm=float(h[i]),
                sole_edge=onset,post_support_margin_mm=float(post_margin.min()))


def check_planted(row,h,theta,x0,x1,window,central,sole=130.):
    h,theta,x0,x1=np.broadcast_arrays(h,theta,x0,x1)
    shape=h.shape
    valid=np.ones(h.size,dtype=bool)
    phase=[]
    xw=[]; xa=[]
    for x in (x0.ravel(),x1.ravel()):
        e=k.rotate(np.column_stack((x,50-h.ravel())),-theta.ravel())
        q=np.broadcast_to(row[:13],(len(x),13))
        pose,regular=k.inverse(q[:,:10],e)
        keep,ev,gamma=driving_state(row,pose[0],pose[1],pose,theta.ravel(),window)
        valid &= regular&keep&(abs(ev['H']-h.ravel())<1e-6)
        phase.append(gamma.reshape(*shape,2))
        xw.append(ev['world'][-1][:,0])
        xa.append(ev['caster'][:,0])
    aux=xa[0] if central else xa[0]+xa[1]
    xc=(WHEEL_MASS*(xw[0]+xw[1])+AUX_MASS*aux)/MASS
    lo,hi=support_interval(x0.ravel(),x1.ravel(),sole)
    shift=np.clip((lo+hi)/2-xc,-25,25)
    margin=np.minimum(xc+shift-lo,hi-xc-shift)
    return valid.reshape(shape),margin.reshape(shape),phase


def planted_approach(row,event,window,central,sole=130.):
    """Search a connected, constant foot-spacing approach to the E/W contact manifold."""
    end_h,end_p,end_x,end_other=event[:4]
    delta=end_x-end_other
    h=np.linspace(800,end_h,1+int(np.ceil((800-end_h)/3)))
    dx=np.arange(-110.,111.,2.)
    limit=np.ceil(max(15.,abs(row[9]))*2)/2
    dp=np.arange(-limit,limit+.01,.5)
    xg,pg=np.meshgrid(dx,dp,indexing='ij')
    origin=(len(dx)//2,len(dp)//2)
    costs=np.full(xg.shape,np.inf)
    costs[origin]=0.
    snapshots=[]
    for i,hi in enumerate(h[:-1]):
        scale=(800-hi)/(800-end_h)
        xg_i=delta/2+scale*(end_x-delta/2)+xg
        pg_i=scale*end_p+pg
        valid,margin,_=check_planted(row,hi,pg_i,xg_i,xg_i-delta,window,central,sole)
        valid &= (margin>=0)&(abs(pg_i)<=limit)
        if i:
            costs=minimum_filter(costs,size=(7,9),mode='constant',cval=np.inf)
            costs=costs+0.002*xg**2+0.01*pg**2+1/(1+np.maximum(margin,0))
        costs=np.where(valid,costs,np.inf)
        if not np.isfinite(costs).any():
            return dict(connected=False,lowest_height_mm=float(hi))
        snapshots.append(costs)
    x_index,p_index=origin
    indices=[origin]
    for cost in snapshots[::-1]:
        l=max(0,x_index-3); r=min(cost.shape[0],x_index+4)
        u=max(0,p_index-4); d=min(cost.shape[1],p_index+5)
        nbr=cost[l:r,u:d]
        if not np.isfinite(nbr).any():
            return dict(connected=False,lowest_height_mm=float(h[-2]))
        ij=np.unravel_index(nbr.argmin(),nbr.shape)
        x_index=l+ij[0]; p_index=u+ij[1]
        indices.append((x_index,p_index))
    xidx,pidx=np.array(indices[::-1]).T
    q=(800-h)/(800-end_h)
    xp=delta/2+q*(end_x-delta/2)+dx[xidx]
    pp=q*end_p+dp[pidx]
    steps=np.arange(4*(len(h)-1)+1)/4
    h_f,x_f,p_f=(np.interp(steps,np.arange(len(h)),v) for v in (h,xp,pp))
    regular,margin,phase=check_planted(row,h_f,p_f,x_f,x_f-delta,window,central,sole)
    good=regular&(margin>=-1e-8)
    if not good.all():
        return dict(connected=False,lowest_height_mm=float(h_f[np.flatnonzero(~good)[0]]))
    return dict(connected=True,lowest_height_mm=float(end_h),min_margin_mm=float(margin.min()),
                foot_separation_mm=float(delta),
                data=np.column_stack((h_f,p_f,x_f,x_f-delta,margin,*phase)).tolist())


def approach_motor(row,data,central,sole=130.):
    h,pitch,x0,x1=data[:,:4].T
    jac=[]; wheel=[]; aux=[]
    for x in (x0,x1):
        e=k.rotate(np.column_stack((x,50-h)),-pitch)
        pose,_=k.inverse(np.broadcast_to(row[:10],(len(x),10)),e)
        shape=b.evaluate(np.broadcast_to(row[:13],(len(x),13)),pose,pitch)
        jac.append([mat[:,1,:]/1000 for mat in matrices(row,dict(pose=pose,pitch=pitch))])
        wheel.append(shape['world'][-1][:,0])
        aux.append(shape['caster'][:,0])
    share=np.linspace(.125,.875,301)
    xc=(WHEEL_MASS*(wheel[0]+wheel[1])+AUX_MASS*(aux[0] if central else aux[0]+aux[1]))/MASS
    sole_center=x0[:,None]*share+x1[:,None]*(1-share)
    possible=abs(sole_center-xc[:,None])<=sole+25.
    score=[]
    for leg,distribution in enumerate((share,1-share)):
        je,jw,ja=jac[leg]
        aux_mass=AUX_MASS*(float(leg==0) if central else 1.)
        t=(je[:,None,:]*(MASS*distribution)[None,:,None]
           -(WHEEL_MASS*jw+aux_mass*ja)[:,None,:])*g.G/2
        score.append(abs(t).max(axis=2))
    envelope=np.minimum(np.where(possible,np.maximum(*score),np.inf).min(axis=1),1e6)
    return envelope


def two_wheel_witnesses(main_and_caster, other_main_and_foot, central, sole=130.):
    """Can the second wheel add support before the first caster makes contact?"""
    grid={}
    for point in other_main_and_foot:
        grid.setdefault(tuple(point[:2]),[]).append(point)
    best=-np.inf; cases=0
    for left in main_and_caster:
        for right in grid.get(tuple(left[:2]), []):
            cases+=1
            xw0,xw1=left[3],right[3]
            lo_r=min(right[2]-sole,xw1)
            hi_r=max(right[2]+sole,xw1)
            lo=xw0+min((lo_r-xw0)*(2/9),(lo_r-xw0)*(6/7))
            hi=xw0+max((hi_r-xw0)*(2/9),(hi_r-xw0)*(6/7))
            xa=left[4] if central else left[4]+right[4]
            xc=(WHEEL_MASS*(xw0+xw1)+AUX_MASS*xa)/MASS
            adjusted=np.clip((lo+hi)/2,xc-25.,xc+25.)
            best=max(best,min(adjusted-lo,hi-adjusted))
    return dict(sample_pairs=cases,best_sagittal_margin_mm=float(best) if np.isfinite(best) else None)


def assess_support(name,row,window,hstep=4,pstep=1.):
    ev=b.route(row,1201)
    limit=max(15.,abs(row[9]))
    pitches=np.unique(np.r_[np.arange(-limit,limit+1e-9,pstep),-15,0,15,row[9],limit])
    heights=np.arange(385,801,hstep)
    output=dict(name=name,height_step_mm=hstep,pitch_step_deg=pstep,window=window,
                end=support_polygons(row,ev),synchronous=sync_transfer(row,ev,True))
    state_sets={}
    for style in ('W','A','WA'):
        blocks=list(first_contact_states(row,style,heights,pitches,window))
        states=np.concatenate(blocks) if blocks else np.empty((0,9))
        state_sets[style]=states
        info=dict(states=len(states))
        if len(states):
            info.update(height_range_mm=[float(states[:,0].min()),float(states[:,0].max())],
                        sagittal_E_range_mm=[float(states[:,2].min()),float(states[:,2].max())])
            for central in (True,False):
                tag='central' if central else 'independent'
                stage='one_wheel' if style=='WA' else 'two_feet'
                info[tag]=counterpart(row,states,window,central,FOOT_SEPARATION,stage=stage)
        output[style]=info
    output['planted']={}
    output['two_wheel_overlap']={}
    for tag in ('central','independent'):
        output['two_wheel_overlap'][tag]=two_wheel_witnesses(state_sets['WA'],state_sets['W'],tag=='central')
        feet=output['W'].get(tag,{}).get('130',{})
        if (feet.get('margin_mm') or -1) > 0 and hstep<=4:
            approach=planted_approach(row,feet['state'],window,tag=='central')
            if approach['connected']:
                data=np.asarray(approach['data'])
                torque=approach_motor(row,data,tag=='central')
                approach['max_minimax_planar_motor_torque_Nm']=float(torque.max())
                approach['first_main_touch_motor_torque_Nm']=float(torque[-1])
            output['planted'][tag]=approach
    return output


def main():
    cases={}
    for name in ('B5','B2','B3'):
        row=g.sources()[name]
        details=assess_support(name,row,40 if name=='B3' else 20)
        cases[name]=details
        print(name,details['W']['states'],details['A']['states'],flush=True)
    (g.OUT/'连续支撑与辅助轮布局.json').write_text(json.dumps(cases,ensure_ascii=False,indent=2),'utf-8')


if __name__ == '__main__':
    main()
