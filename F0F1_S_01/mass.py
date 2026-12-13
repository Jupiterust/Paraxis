"""S. Transport frozen C/P/W0 and N16 material centres on exact G2 roots.
SI. Coordinates and forces use the common world frame. D differentiates local
material position at fixed CPE with respect to (pitch,sigma*roll).
"""
from pathlib import Path
import csv,hashlib,io,json
import numpy as np
from flint import arb as A,ctx
ROOT=Path(__file__).resolve().parents[1]
INPUTS={
  "F0F1_resume04/run/G0/context.json": "7BCFCF372D85C3C0269F73BE519D742B7E6D501E9D4523A9A35CDF7BAAD53DF2",
  "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/mechanics.py": "0B371A27E1AC907AD8A380BD370B48DFB8FDC42E304F9CF06D0EBF58C310762F",
  "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/fixed_inputs.py": "78A1C33E3B9EA1AF006318E0D367325BEF2B27078A7A57132E622A83EC88ACC4",
  "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/F1同姿质量与支承接口原量.json": "A61B87F9869AC4AC976957A81A06039C28B1A9FC29BD51D0835969F571C21231",
  "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_C021中心化质量与五杆有限几何/CAD电机中心映射.json": "C23FA0757E6C31901E1FED32145804C586E3CFB4B79E76C56B89BA3DB0BD5FDE",
  "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7真实足踝机构双侧回代/项目签批_冻结候选与运行登记.json": "A34134D13D1BF6A9BAF277E3E2FF7A9F936386BD074AEB89780637286787CD03",
  "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7水平足板_第一阶段SolidWorks/HP_板件变化与质量对照.csv": "783CA41430EBEE806BBEDE5B2D713B101C7A3B1C7B1A6B5EDCC676B7B861A29B",
  "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16十二轴整机与双侧卸载/n16_model.py": "D819777177AD8E166960B81F560162D467E5704B0DE793A760075CD1AE617D92"
}
def read_inputs():
    raw={}
    for rel,h in INPUTS.items():
        data=(ROOT/rel).read_bytes()
        if hashlib.sha256(data).hexdigest().upper()!=h:raise ValueError(rel)
        if rel.endswith('.json'):raw[Path(rel).name]=json.loads(data)
        elif rel.endswith('.csv'):raw[Path(rel).name]=list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
    return raw
src=read_inputs()
context=src['context.json']
f1=src['F1同姿质量与支承接口原量.json']
if f1['D_F1_pose_card']!=context['body']:raise ValueError('moving pelvis')
motors=src['CAD电机中心映射.json']['motors']
aa2,=[item for item in src['项目签批_冻结候选与运行登记.json']['candidates'] if item['id']=='AA2']
retained=[a for a in aa2['parts'] if not a['part'].endswith(('_motor_stator_rotor','_reduction_housing','_driven_flange'))]
plate,=[r for r in src['HP_板件变化与质量对照.csv'] if r['profile']=='HPT_slot32']
plate_shift=json.loads(plate['CAD_local_CoM_delta_mm'])
nominal={p['name']:p for p in f1['mass']['parts']}
def check(test,what):
    if not test:raise ValueError(what)
def balls(v,r=0):
    a=np.asarray(v)
    return np.asarray([A(float(x),r) for x in a.flat],object).reshape(a.shape)
def span(pair):return A(pair[0]).union(A(pair[1]))
def vec(a,b,c):return np.asarray([a,b,c],object)
def cross(a,b):return vec(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def rot(t,i):
    a,b=(i+1)%3,(i+2)%3
    M=balls(np.eye(3))
    M[a,a]=M[b,b]=t.cos()
    M[a,b]=-t.sin()
    M[b,a]=t.sin()
    return M
def ray(ph,th):return vec(th.sin()*ph.sin(),th.cos(),-th.sin()*ph.cos())
def mass_sum(items):return sum((x['m'] for x in items),A(0))
def first(items):return sum((x['r']*x['m'] for x in items),balls([0,0,0]))
def part(name,m,r,**fields):
    check(abs(m-nominal[name]['m'])<A('1e-11'),'weight '+name)
    return dict(name=name,m=m,r=r,**fields)
def side(row,i,lo=None,hi=None):
    check(i in (0,1) and ctx.prec>=128,'side or precision')
    lo=row['lo'] if lo is None else lo
    hi=row['hi'] if hi is None else hi
    check(row['lo']<=lo<=hi<=row['hi'],'interval')
    s=span([lo,hi])
    sig=1-2*i
    prefix='LR'[i]+'_'
    cert=row['kinematics'][i]
    dc=row['drive'][i]
    check(cert['side']==i and cert['plane_sign']==1,'plane')
    u=np.array([A(v)+A(w)*(s-A(row['k'])/8)+span(e)
                for v,w,e in zip(cert['anchor_u'],cert['anchor_du'],cert['delta_K'],strict=True)],object)
    r,p=u[4:]
    d=context['des']
    g=context['seeds']['LR'[i]]
    X,Y,Z=balls(np.eye(3))
    z=Z*A('.014')
    b=balls(context['body'])
    world_R=rot(b[4],2)@rot(-b[3],1)@rot(b[2],0)
    mid=b[[0,1,5]]
    hip=mid-(world_R@Y)*(sig*A(d['track'])/2)
    sole=(X*(i*s*16)-Y*125*sig+Z*(50+i*5*(1-s)))/1000
    Rx=rot(r,0)
    Py=rot(-p,1)
    R=Rx@Py.T
    E=sole+z-Rx@z
    # At a root R REST = Q, so C, P and both wheels can be reconstructed
    # directly from E. Use ray D only, reducing dependency inflation.
    Q=R@balls(context['rest'][i],2e-12)
    x=Q[:,0]
    n=-Q[:,1]
    oc,od,ce,dp=balls(d['lengths'])
    C=E-x*ce
    D=hip+(world_R@ray(*u[2:4]))*od
    P=E-x*(ce*(1-A(d['row'][4])))
    W=E-x*(ce*(1-A(d['wheel_ratio'])))
    off=balls(d['caster_offset'])
    aux=C+x*off[0]+cross(n,x)*off[1]
    xyz=np.stack((C,D,P,E,W,aux))
    rc=hip+(world_R@ray(*u[:2]))*oc
    check(all(a.overlaps(b) for a,b in zip(C,rc)),'C alignment')
    rods=[part(prefix+k,m,pos) for k,m,pos in zip(('OC','OD','CPE','DP','WM','WA'),
          (A('.52')*oc,A('.52')*od,A('.40')*ce,A('.48')*dp,A(1),A('.23')),
          ((hip+C)/2,(hip+D)/2,(C+E)/2,(D+P)/2,W,aux),strict=True)]
    foot=[]
    def deriv(local,kind):
        a=cross(-Y,local) if kind in ('S','I') else Z*0
        c=cross(-sig*(Py@X),local-Py@z) if kind=='S' else Z*0
        return np.stack((a,c),1)
    def add(k,m,local,kind,dd=None):
        dd=deriv(local,kind) if dd is None else dd
        foot.append(part(prefix+k,m,E+R@local,local=local,D=dd,host=kind))
    def sole_local(v):return Py@(Rx.T@(v-z)+z)
    for item in retained:
        v=balls(item['offset_mm'])*balls([1,sig,1])/1000
        h=item['host']
        host={'carrier':'I','CPE':'CPE','sole':'S'}[h]
        loc=Py@v if host=='I' else balls(context['rest'][i],2e-12)@v if host=='CPE' else sole_local(v)
        add(item['part'],A(item['kg'],1e-16),loc,host)
    add('add A sole',A('.1736'),sole_local((balls([-25,0,-25])+balls(plate_shift,1e-12))/1000),'S')
    # G2 angle lift is math crank; trans maps (roll,pitch) -> physical crank.
    # Reorder columns and undo sigma once to obtain d(physical)/(dp,d(sigma*r)).
    Jp=np.array([[span(line[1]),sig*span(line[0])] for line in dc['transmission']],object)
    for j in range(2):
        sg=g['axis_sign'][j]
        t=span(dc['cranks'][j]['angle'])
        check(sg==dc['cranks'][j]['axis_sign'] and g['a'][j]==[0,1,0],'crank axis')
        o=balls(g['o'][j],2e-14)
        arm=rot(t,1)@balls(g['e'][j],2e-14)
        pin=o+arm
        eye=sole_local(balls(g['sole_points'][j],1e-16))
        du=np.outer(cross(Y,arm),sg*Jp[j])
        dv=deriv(eye,'S')
        idx=str(j+1)
        add('驱动'+idx,A('.210'),o-balls(g['physical_outward'][j])*A('.008'),'CPE')
        add('曲柄'+idx,A('.020'),(o+pin)/2,'曲柄',du/2)
        add('长杆'+idx,A('.040'),(pin+eye)/2,'长杆',(du+dv)/2)
    add('支承桥',A('.080'),(balls(g['center'],2e-14)+balls(g['F'],2e-14))/2,'CPE')
    add('夹具',A('.030'),balls(g['F'],2e-14),'CPE')
    check(len(foot)==14 and abs(mass_sum(foot)-A('1.0436'))<A('1e-12'),'foot mass')
    return dict(side=i,xyz=xyz,hip=hip,n=n,q=u[:4],R=R,world_R=world_R,mid=mid,
                foot=foot,rod=rods,Jp=Jp,first=first(foot+rods),u=u,sole=sole)
def chassis(L,R):
    check(L['side']==0 and R['side']==1 and len(motors)==8,'mass sides')
    mid,body=L['mid'],L['world_R']
    org=mid+body[:,2]*A('.075')
    fixed=[part('battery',A('.650'),org)]
    for m in motors:
        pos=mid+body@(balls(m['math_body_center_mm'],1e-12)/1000)
        fixed.append(part(m['instance'],A('.780'),pos))
    rem=15-mass_sum(fixed+L['rod']+L['foot']+R['rod']+R['foot'])
    check(rem>0,'remaining')
    fixed.append(part('remaining_chassis',rem,org))
    return fixed
def total(L,R):
    return first(chassis(L,R))+L['first']+R['first']
