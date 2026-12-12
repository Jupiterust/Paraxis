"""Read-only Q1 input audit and same-point kinematics. No optimizer or trial pose."""
import csv
import hashlib
import io
import json
import math
import re
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from mpmath import iv
from scipy.spatial.transform import Rotation

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
TASKS = BASE / '第六轮_任务书待联合审核'
OLD = BASE / '第六轮_O7P7-N16三轮支撑X终点首个空间有限步'
MOVE = BASE / '第六轮_O7P7-N16三轮支撑局部延拓与方向效率'
I = BASE / '第六轮_O7P7-N16十二轴整机与双侧卸载'
GEO = BASE / '第六轮_O7P7-N16三轮支撑左足与足位联合改善方向'
PREFIX = 'Paraxis_O7P7-N16三轮支撑空间协调降足局部延拓与偏航窗口效率'
SHA = '0F20715863A4EAE550D0691FA860B36652812784613DB4CBD068EE22DB316761'
SIGN = '9604F852C173BED6AC64FF00E6A0C7292972B5707E71E930E17912E10321A213'
PROPOSAL = '0B60D34E63AE4ECB4043535F42FC0536633F84A5B3B1AC37998A66BE9CAF9C27'
KEEP = (0,2,3)
UP = np.array([0.,0.,1.])
EYE = np.eye(24)
COL = np.r_[[.1]*3,[1.]*21]
iv.dps = 50
mp.mp.dps = 65

def encode(x):
    if isinstance(x, (np.ndarray, np.generic)):
        return x.tolist()
    if isinstance(x, Path):
        return str(x)
    raise TypeError(type(x))

def out(name, data):
    (OUT/name).write_text(json.dumps(data, ensure_ascii=False, indent=2, default=encode, allow_nan=False)+'\n', encoding='utf8')

def sha(data):
    return hashlib.sha256(data).hexdigest().upper()

class Inputs:
    def __init__(self):
        self.data = {}
        self.expected = {}

    def pin(self, p, fp, n, source):
        p = Path(p).resolve()
        if p in self.expected:
            assert self.expected[p][:2] == (fp,n), p
        else:
            self.expected[p] = fp,n,str(source)

    def b(self, p, use):
        p = Path(p).resolve()
        raw = p.read_bytes()
        fp = sha(raw)
        size = len(raw)
        exp,n,src = self.expected.get(p,(None,None,'本次首次实测，执行终检复核'))
        assert (exp is None or exp == fp) and (n is None or n == size),p
        old = self.data.get(p,{})
        assert fp == old.get('sha256',fp),p
        self.data[p] = dict(path=str(p), expected_sha256=exp, expected_bytes=n,
           sha256=fp, bytes=size, source=src, uses=sorted(set(old.get('uses',[])+[use])))
        return raw

    def t(self, p, use):
        return self.b(p,use).decode('utf-8-sig')

    def j(self, p, use):
        return json.loads(self.t(p,use))

    def refs(self, p, use):
        txt = self.t(p,use)
        files = [(p.parent/ref.strip('<>')).resolve() for ref in re.findall(r'\]\((<[^>]+>|[^)]+)\)',txt)]
        for f in files:
            self.b(f,use+'引用')
        return files

    def finish(self):
        for p,rec in self.data.items():
            rec['after_sha256'] = sha(p.read_bytes())
            assert rec['after_sha256'] == rec['sha256'],p
        return list(self.data.values())

def load_inputs():
    r = Inputs()
    t = TASKS / (PREFIX+'_正式执行任务书_v1.0_待三方签批.md')
    p = TASKS / (PREFIX+'_正式研究提案_v1.0_待三方联合审核.md')
    sign = TASKS / (PREFIX+'_正式执行任务书_v1.0_三方签批与负责人执行授权关联.md')
    r.pin(t,SHA,14895,sign)
    r.pin(p,PROPOSAL,8389,t)
    r.pin(sign,SIGN,1880,'本次读取的负责人授权关联')
    assert SHA in r.t(sign,'三方授权')
    mi = OLD/'交付_SHA256.json'
    manifest = r.j(mi,'上次30项交付指纹')
    assert len(manifest)==30
    for name,rec in manifest.items():
        r.pin(OLD/name,rec['sha256'],rec['bytes'],mi)
        r.b(OLD/name,'上次交付逐项复核')
    book_path = OLD/'执行账与输入终检.json'
    book = r.j(book_path,'前置账与传递依赖')
    assert book['used']==dict(A=0,B=0,C=1,D=1) and book['cumulative']==12377
    for rec in book['source_files']:
        r.pin(rec['path'],rec['sha256'],rec['bytes'],book_path)
        r.b(rec['path'],'上轮读取的传递依赖')
    assert len(r.refs(t,'执行任务书'))==9
    r.refs(p,'获批提案')
    plan = r.j(OLD/'A_唯一目标与接触键.json','原七输入及接触键')
    old_task = TASKS/'Paraxis_O7P7-N16三轮支撑X终点等收差净恢复方向首次空间有限步验证_正式执行任务书_v1.0_待三方签批.md'
    assert sha(r.b(old_task,'前次签批稿'))==plan['plan_sha']==book['task']
    q = r.j(OLD/'B_唯一端点四项改善与滚动.json','Q1同帧刚体')
    x = r.j(MOVE/'X_End_B几何.json','旧段原始初值')
    k = r.j(GEO/'A_状态与指纹.json','原杆长、绝对轴及分支')['frozen_geometry']
    ref = r.j(MOVE/'A_签批回归与路线冻结.json','C1固定机身和参考足印')
    ap = r.j(I/'A0_签批附录34项指纹.json','N16和材料面源索引')
    for n in (24,25,33,34):
        a = next(v for v in ap['appendix'] if int(v['id'])==n)
        r.pin(a['path'],a['expected'],a['nbytes'],I/'A0_签批附录34项指纹.json')
        r.b(a['path'],'N16和材料面冻结配置')
    assert plan['key']==q['key'] and q['only_mode']=='K012' and q['pass_']
    assert q['s']==plan['s']==ref['s']==17/1024 and q['lambda_target']==.1
    assert np.array_equal(q['body_world_ref_m'],ref['Q_pose_reference'])
    assert '封存' in r.t(OLD/'三方正式结项与余额封存_v1.0.md','前置停点及余额')
    return r,book,plan,q,x,k,ref,ap

def a(x):
    return np.asarray(x,dtype=float)

def mx(x):
    return float(np.max(np.abs(x),initial=0.))

def skew(v):
    x,y,z=v
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0.]])

def bodyrot(body):
    return Rotation.from_euler('xyz',a(body)[2:5]*[1,-1,1])

def yaw(h):
    return np.array([np.cos(h),np.sin(h),0.])

def start(q,k,ref):
    body = a(q['body'])
    b = body[[0,1,5]]
    R = bodyrot(body).as_matrix()
    P = [{key:a(p[key]) for key in 'OCDPEWA'} for p in q['model_points']]
    h = [float(np.arctan2(w['axis'][0],-w['axis'][1])) for w in q['end_wheels'][::2]]
    log = (bodyrot(body)*bodyrot(ref['Q_pose_reference']).inv()).as_rotvec()
    assert abs(h[0]-q['left_sole_yaw_rad'])<1e-15 and abs(h[1])<1e-15
    assert mx(np.rad2deg(log)-q['window']['body_rotation_deg'])<1e-13
    assert mx(b+np.array([[0,-k['track']/2,0],[0,k['track']/2,0]])@R.T-a([p['O'] for p in P]))<1e-15
    for i,p in enumerate(P):
        for M,N,key in [('O','C','OC'),('O','D','OD'),('C','P','CP'),('D','P','DP'),('C','E','CE')]:
            assert abs(np.linalg.norm(p[M]-p[N])-k[key])<1e-13
        U=yaw(h[i])
        n=np.cross(U,UP)
        assert mx(n-q['end_wheels'][2*i]['axis'])<1e-13
        assert float((p['C']-p['O'])@U)<0
        # D is the positive OC/P plane-circle intersection.
        assert (p['D']-p['O'])@np.cross(n,p['P']-p['O'])>0
    return b,R,P,h,log

def explicit(t,k,q,u):
    b,R,points,head,lg=t
    u=a(u)
    om=u[3:6]
    hip_rates=[np.cross(om,p['O']-b) for p in points]
    vb=a([u[0]*.001,-hip_rates[1][1],u[1]*.001])
    v=np.zeros(24)
    v[:3]=vb
    v[3:6]=om
    OJ=[]
    by=R[:,1]
    for i,p in enumerate(points):
        O,C,D,P,E,W,A=[p[key] for key in 'OCDPEWA']
        U=yaw(head[i])
        Y=np.cross(UP,U)
        vo=vb+hip_rates[i]
        rate_h=-(vo@Y)/((W-O)@U) if i==0 else 0.
        T=-(E-C)[2]/((E-C)@U)
        gamma=np.arctan2(-(E-C)[2],(E-C)[0])
        rate_T=(1+np.tan(gamma)**2)*U[0]*u[2]*(1-i)-np.tan(gamma)*U[1]*rate_h
        rate_ce_x=-k['CE']*T*rate_T/(1+T*T)**1.5
        rate_ce_z=-k['CE']*rate_T/(1+T*T)**1.5
        rate_c_z=-vo[2]-k['w']*rate_ce_z
        cx=(C-O)@U
        cz=(C-O)[2]
        rate_c_x=-cz*rate_c_z/cx
        vc=vo+rate_c_x*U+cx*rate_h*Y+rate_c_z*UP
        vcpe=rate_h*UP+rate_T/(1+T*T)*Y
        ve=vc+np.cross(vcpe,E-C)
        vp=vc+np.cross(vcpe,P-C)
        va=vc+np.cross(vcpe,A-C)
        vw=vc+np.cross(vcpe,W-C)
        dc=(D-O)@U
        # Relate the D longitudinal/vertical rates to the two radial
        # closures.  The remaining direction is fixed by the common plane.
        r1=D-O
        r2=D-P
        lateral=vo+dc*rate_h*Y
        mat=np.stack([a([row@U,row[2]]) for row in (r1,r2)])
        dxy=np.linalg.solve(mat,a([r1@(vo-lateral),r2@(vp-lateral)]))
        vd=lateral+U*dxy[0]+UP*dxy[1]
        for j,(r,vel,key) in enumerate(((C-O,vc,'OC'),(D-O,vd,'OD'))):
            rel=vel-vo-np.cross(om,r)
            jl=-np.cross(by,r)
            theta=np.arctan2(np.linalg.norm((r@R)[[0,2]]),(r@R)[1])
            phi=np.arctan2((r@R)[0],-(r@R)[2])
            jt=R@(k[key]*a([np.cos(theta)*np.sin(phi),-np.sin(theta),-np.cos(theta)*np.cos(phi)]))
            v[6+4*i+2*j]=rel@jl/(jl@jl)
            v[7+4*i+2*j]=rel@jt/(jt@jt)
        v[15+3*i]=rate_T/(1+T*T)
        v[16+3*i]=rate_h
        for j,vel in enumerate((vw,va)):
            n=2*i+j
            card=q['end_wheels'][n]
            axis=a(card['axis'])
            if n in KEEP:
                v[20+n]=np.cross(axis,UP)@vel/card['radius']-axis@vcpe
        OJ.append(dict(O=vo,C=vc,D=vd,P=vp,E=ve,W=vw,A=va,omega=vcpe,head=rate_h,pivot=np.linalg.det(mat)))
    return v,OJ

def jlog(v):
    K=skew(v)
    rr=v@v
    # Bernoulli series coefficient error < 1e-19 for |v|<.002.
    c=1/12+rr/720+rr*rr/30240
    assert rr<4e-6
    return np.eye(3)-.5*K+c*K@K

def columns(t,k,q):
    M=[]
    P=[]
    for u in np.eye(6):
        v,p=explicit(t,k,q,u)
        M.append(v)
        P.append(p)
    M=a(M).T
    pL=a([p[0]['E'] for p in P]).T*1000
    pR=a([p[1]['E'] for p in P]).T*1000
    JL=np.rad2deg(jlog(t[-1]))
    JZ=np.r_[np.zeros(3),JL[2]]
    rows=a([-pL[2],pL[0]-pR[0],-1000*M[0],pL[0],JZ])
    return M,P,rows

def quick(t,k,q,plan):
    M,P,rows=columns(t,k,q)
    u0=a(plan['fixed_full_input'][:6])
    u0=u0/(rows[0]@u0)
    base=rows@u0
    print('base',u0,base,flush=True)
    J=np.vstack((rows[:2],rows[2]-rows[3]))
    yes=[0,2,5]
    no=[1,3,4]
    cs={'原路线延续':u0}
    for key,roll in [('升降偏航协调',u0[3]),('横滚协同',u0[3]-u0[5]/32)]:
        u=u0.copy()
        u[no]=[.75*u0[1],roll,u0[4]]
        u[yes]=np.linalg.solve(J[:,yes],a([1,base[1],0])-J[:,no]@u[no])
        print(key,u,rows@u,'roll',np.rad2deg(jlog(t[-1])@u[3:])[0],flush=True)
        cs[key]=u
    return M,P,rows,cs,J

if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf8')
    r,book,plan,q,x,k,ref,ap=load_inputs()
    t=start(q,k,ref)
    quick(t,k,q,plan)

