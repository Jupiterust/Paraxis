from pathlib import Path
import json, sys
import numpy as np

here=Path(__file__).resolve().parent
params=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else here/"共面_铰心参数.json").read_text(encoding="utf-8-sig"))
dest=Path(sys.argv[2]) if len(sys.argv)>2 else here/"共面_杆件轮廓.tsv"
X=np.array(params["cad_frame"]["axis_X"],float)
U,V=map(np.array,(params["cad_frame"]["forward"],-np.array(params["cad_frame"]["down"])))
dim=params["lower_envelopes"]
L=params["links_mm"]
def norm(x):return np.linalg.norm(x)
def unit(x):return x/norm(x)
def left(x):return np.array([-x[1],x[0]])
def circle(point, radius, length, sign):
    a=norm(point)
    co=(radius**2-length**2+a**2)/(2*a)
    h=radius**2-co**2
    if h<=0:raise ValueError("The joint lengths do not close on the selected standing branch.")
    return co*unit(point)+sign*np.sqrt(h)*left(unit(point))
def world(v):return v[0]*U+v[1]*V
def planar(v):return np.array([np.dot(v,U),np.dot(v,V)])
E=np.array([0.,-params["standing"]["OE_mm"]])
c_expected=planar(params["standing"]["C_mm"])
d_expected=planar(params["standing"]["D_mm"])
side=lambda a,b:np.sign(a[0]*b[1]-a[1]*b[0])
C=circle(E,L["OC"],L["CP"]+L["PE"],side(E,c_expected))
P=C+(E-C)*L["CP"]/(L["CP"]+L["PE"])
D=circle(P,L["OD"],L["DP"],side(P,d_expected))
C,D,P,E=map(world,(C,D,P,E))

parts={}
def coords(*items):
    return np.concatenate([np.atleast_1d(x) for x in items])
def add(role):
    parts[role]=[]
    return parts[role]
def cyl(p,n,r,l,op='+'):
    return [op,'cyl',*coords(p,n,r,l)]
def arc(p,n,a,b,r,op='+'):
    return cyl(p+a*n,n,r,b-a,op)
def rod(a,b,r):
    return cyl(a,unit(b-a),r,norm(b-a))
def box(a,b,width,depth):
    n=unit(b-a); z=np.cross(X,n)
    return ['+','box',*coords((a+b)/2-z*depth/2,X,n,z,width,norm(b-a),depth)]

for name,J,bore in [("OC_fork",C,"C_P3_mm"),("OD_fork",D,"D_J3_face_mm")]:
    q=add(name)
    seat=np.array(params["interfaces"][bore],float)
    radial=unit(J)
    # Preserve the current output face station on the newly solved radial axis.
    if np.dot(unit(seat),radial)<1-1e-10:seat=norm(seat)*radial
    heel=J-15*radial
    inner,outer=dim["D_fork_inside_half_width_mm"],dim["D_fork_outside_half_width_mm"]
    q.extend([cyl(seat,radial,4.5,7),cyl(seat-.1*radial,radial,3.83,7.2,'-'),
              rod(seat+5*radial,heel+radial,3.9),rod(heel-outer*X,heel+outer*X,4.)])
    for a,b in [(-outer,-inner),(inner,outer)]:
        offset=((a+b)/2)*X
        q.extend([box(heel+offset,J+offset,b-a,8.2),arc(J,X,a,b,8.5)])
    q.append(arc(J,X,-outer-1,outer+1,3.06,'-'))

q=add("CPE")
n=unit(E-C); r=dim["main_rod_radius_mm"]; half=dim["CPE_eye_half_width_mm"]
q.extend([rod(C+13*n,E-13*n,r),box(C,C+15*n,2*half,9),box(E-15*n,E,2*half,9)])
for j in (C,P,E):q.append(arc(j,X,-half,half,9))
for j in (C,P,E):q.append(arc(j,X,-8,8,dim["P_bore_radius_mm"],'-'))

q=add("DP")
n=unit(D-P)
start,end=dim["P_fork_bridge_begin_from_P_mm"],dim["P_fork_bridge_end_from_P_mm"]
inner,outer=dim["P_fork_inside_half_width_mm"],dim["P_fork_outside_half_width_mm"]
q.extend([rod(D-13*n,P+(end-2)*n,r),box(D,D-15*n,8,9),arc(D,X,-4,4,9),
          box(P+start*n,P+end*n,2*outer,9)])
for a,b in [(-outer,-inner),(inner,outer)]:
    offset=(a+b)/2*X
    q.extend([box(P+offset,P+(start+2)*n+offset,b-a,9),arc(P,X,a,b,dim["P_ear_outer_radius_mm"])])
q.extend([arc(D,X,-8,8,3.08,'-'),arc(P,X,-outer-.8,outer+.8,dim["P_bore_radius_mm"],'-')])
for name,J,pin_half in [("C_pin",C,10.25),("D_pin",D,10.25),("P_pin",P,dim["P_pin_half_length_mm"]),("E_pin",E,7.5)]:
    add(name).append(arc(J,X,-pin_half,pin_half,dim["P_pin_radius_mm"]))

with dest.open("w",encoding="ascii",newline="\n") as out:
    for name,stock in parts.items():
        out.write(f"part\t{name}\tlower\t0.31\t0.55\t0.67\n")
        for s in stock:
            out.write("\t".join(str(x) for x in s)+"\n")
print(f"Wrote {len(parts)} part definitions to {dest}")
