from bay import *
src=Path('E:/Paraxis')
frame={r['id']:v for r,v in zip(readcsv(src/'M4L_20261216/frameB.csv'),get(src/'M4L_20261216/L01B_frame.step'),strict=True)}
old=g.block(-30,-84,49,60,168,52)
print('old battery vs beam mm3',common6(old,frame['rail110']))
d=build()
v=sum(vol(q)for k,q in list(d.items())[5:])
for t in [None,.6,.8]:
 V=v if t is None else v-2*(318*(10-2*t)*(6-2*t)+130*(12-2*t)*(4-2*t))
 print(t,V,V*.0027,221.44-V*.0027)
r=[]
for m in [550,650,750]:
 for z in [136,146,156]:
  r.append(dict(m_g=m,z_mm=z,new_mass_g=15000+m-650,dQ_gmm=m*z-650*75,dCOM_mm_at_constant_15kg_and_rest_at_z75=m*(z-75)/15000,My_support_battery_only_Nm=m*9.81*83*sin(radians(20))/1e6))
out10('budget.csv',r);print(r[3])
p=src/'first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B'
files=[src/'F0F1_S_01/mass.py',p/'第六轮_C021中心化质量与五杆有限几何/Paraxis_中心化质量布局下C021下部五杆有限几何对照结项报告.md',p/'第六轮_O7P7水平A板_真实足踝与执行器适配_第一关/02_6013-30厂家与Nailong证据.md',src/'M3_M4_Engineering_20261214/M3_M4_REPORT.md',src/'M4L_20261216/REPORT.md',src/'M4L_20261216/L01B_frame.step',src/'M4L_20261216/baseL.py',src/'M4L_20261216/makeL.py',src/'M4L_20261216/frameB.csv',src/'M4K2R11_20261216/K12S_local.step']
out10('source.csv',[dict(path=f.relative_to(src).as_posix(),sha256=hashlib.sha256(f.read_bytes()).hexdigest())for f in files])

