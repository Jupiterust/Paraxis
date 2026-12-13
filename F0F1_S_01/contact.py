"""S: explicit 1440 x 3 contact selection on full 5 mm squares.

A patch has 36 equal forces, four patches use signs i,j in {-1,+1}.
Its nominal world centroid is (-120+15*i, -125+35*j) mm.
The load fraction (1+i*u+j*v)/4 sums to 1. Thus the actual centroid
equals center + column_x*u + column_y*v. The inverse below uses all
allowed patches' centroid errors and is a proof for exact inputs as well.
No inferred contact for an empty cell or for the right plate at s=1.
"""
from pathlib import Path
from functools import lru_cache
import hashlib,math
import numpy as np
from flint import arb as A

BASE=Path(__file__).resolve().parents[1]/'first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载'
SOURCES={
'C-Z_LP矩阵与格序.npz':'e2a722eb7f6584dac5e85e5afb9c5ffaad46f32ff16ab92f57b5199f4032e2e7',
'D-Z原预留槽独立零载/D-Z_LP矩阵与格序.npz':'eba93c5c50df7d451b6e81fb48296b16e74e83cb469830120289832183358828',
'mechanics.py':'0b371a27e1ac907ad8a380bd370b48dfb8fdc42e304f9cf06d0ebf58c310762f',
'static_lp.py':'d9f5550fa658f28c2db8c3171c5a74a55c1f18919b18fef11f3a227b16b8f11a'}
SIGNS=((-1,-1),(-1,1),(1,-1),(1,1))
def cells(i,j):
    return [20*x+y for x in range(3+3*i,9+3*i) for y in range(7+7*j,13+7*j)]
def require(q,s):
    if not q:raise ValueError('contact: '+s)
def low(q):return math.nextafter(float(q.lower()),-math.inf)
def high(q):return math.nextafter(float(q.upper()),math.inf)
def pair(q):return [low(q),high(q)]

@lru_cache(None)
def validate():
    # Read only the frozen Z contact constraints. Their gravity and moment
    # origins are NEVER transplanted into the moving-body calculation.
    idx=np.arange(1440); side=idx//720; x=(idx%720)//20; y=idx%20
    area=np.where((x<4)&(y>=6)&(y<=13),np.where((y==6)|(y==13),20,0),25)
    yc=y*5-47.5
    yc=np.where(area==20, np.sign(yc)*18,yc)
    pos=np.stack([x*5-147.5,yc,np.full(1440,-50)],axis=1)/1000.
    world=pos+np.stack([.016*side,.125*(2*side-1),np.full(1440,.05)],axis=1)
    require(len(set(sum([cells(*s) for s in SIGNS],[])))==144,'patch overlap')
    for s in SIGNS:
        ids=cells(*s)
        require(np.all(area[ids]==25) and np.all(side[ids]==0),'patch cuts')
        require(np.max(np.abs(world[ids,:2].mean(axis=0)-np.array([-120+15*s[0],-125+35*s[1]])/1000))<1e-14,'patch center')
    for name,digest in SOURCES.items():
        p=BASE/name
        require(hashlib.sha256(p.read_bytes()).hexdigest()==digest,'identity '+name)
        if p.suffix!='.npz':continue
        with np.load(p,allow_pickle=False) as z:
            require(list(z['ub_shape'])==[11552,4321] and np.all(z['u'][:11528]==0),'work form')
            require(np.array_equal(side,z['side']) and np.max(abs(area*1e-6-z['area']))<1e-16,'grid')
            require(np.max(abs(pos-z['local']))<1e-14 and np.max(abs(world-z['world']))<1e-14,'position')
            lower=z['lower'];upper=z['upper']
            require(lower[-1]==2e-7 and upper[-1]==1. and np.all(lower[:-1]<=0) and np.all(upper[:-1]>=0),'bounds')
            active=(area>0)&(side==0)
            require(np.all(lower[2:-1:3]==0) and np.max(abs(upper[2:-1:3]-np.where(active,area*.08*.99998,0)))<1e-12,'pressure')
            require(np.all(lower[:-1].reshape(-1,3)[~active]==0) and np.all(upper[:-1].reshape(-1,3)[~active]==0),'strict zero')
            starts=z['ub_rows'];cols=z['ub_columns'];vals=z['ub_values']
            cone=starts[11520]
            rows=np.repeat(np.arange(11520),np.diff(starts[:11521]))
            require(np.all(cols[:cone]//3==rows//8),'cone locality')
            normals=(cols[:cone]%3==2)
            require(np.array_equal(rows[normals],np.arange(11520)) and np.max(abs(vals[:cone][normals]+.45*math.cos(math.pi/8)*.99995))<1e-14,'cone normals')
            for foot in [0,1]:
                ids=idx[side==foot]
                a,b=pos[ids,:2].T
                for t,ref in enumerate((a-.025,-.145-a,b-.045,-.045-b)):
                    i=11520+foot*4+t
                    sl=slice(starts[i],starts[i+1])
                    require(np.array_equal(cols[sl],3*ids+2) and np.max(abs(vals[sl]-ref-2e-8))<1e-14,'cop work')
    return len(SOURCES)

def prove(moment):
    validated=validate()
    require(len(moment)==3 and all(x.is_finite() for x in moment),'moment')
    # Includes point-rounding, archived representation noise and work-row
    # rounding. CoP form uses the same physical material point as balance.
    err=A(0,4e-12)
    x,y=(moment[k]/15+A(0,2e-12) for k in range(2))
    # Each signed average of four centroid perturbations stays within err.
    a=A('.015')+err; b=err; c=err; d=A('.035')+err
    det=a*d-b*c
    require(det>A('.000524'),'centroid inverse')
    dx=x+A('.120')+err;dy=y+A('.125')+err
    u=(dx*d-dy*b)/det; v=(a*dy-c*dx)/det
    F=A('147.15')
    forces=[F*(1+i*u+j*v)/144 for i,j in SIGNS]
    floor=min(low(q) for q in forces);peak=max(high(q) for q in forces)
    head=A('1.99996')-A('1e-11')-A(peak)
    require(floor>0 and head>0,'normal or pressure')
    # All friction work planes above are stricter than physical but permit
    # zero tangent. Exact zeros for all other cells are never perturbed.
    fr=A('.4157')*A(floor)
    require(fr>0,'cone')
    # Local y is world y + 125 mm. Budget independent errors on world, local
    # and row representation well beyond the 2e-12 m frozen point allowance.
    ly=y+A('.125')
    cop=[F*(m-A('2e-8')-A('2e-11')) for m in (A('.025')-x,x+A('.145'),A('.045')-ly,ly+A('.045'))]
    require(all(q>0 for q in cop),'weighted cop')
    return dict(sources=validated,active_squares=144,normal_total_N='147.15',
        capacity_t='0.000001',world_cop_m=[pair(x),pair(y)],local_cop_m=[pair(x),pair(ly)],
        uv=[pair(u),pair(v)],det_lower_m2=low(det),
        patches=[dict(sign=[i,j],ix=[3+3*i,8+3*i],iy=[7+7*j,12+7*j],each_N=pair(q)) for (i,j),q in zip(SIGNS,forces)],
        indexing='left id0 = 20*ix+iy inclusive; all other 1296 cells zero; all tangents and wheels zero',
        positive_square_min_N=floor,positive_square_max_N=peak,
        pressure_upper_kPa=high(A(peak)/(A('0.025')-A('1e-12'))),
        active_pressure_work_slack_N=low(head),active_friction_work_slack_N=low(fr),
        weighted_CoP_work_slack_Nm=[low(q) for q in cop],equilibrium='exact by 2x2 centroid identity')
