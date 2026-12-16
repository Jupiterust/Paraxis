from pathlib import Path
import sys,numpy as np,math
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from src import *
base=Path(__file__).resolve().parent
c=list(csv.DictReader((base/'cylinders.csv').open(encoding='utf-8-sig')))
out=[]
for i,d,n,p0,step in [(0,3.3,6,0,60),(0,1.6,6,30,60),(2,3.4,9,10,40),(2,5.6,9,10,40),(2,4.6,6,0,60),(1,3.4,6,0,60),(3,2.500005,3,80,120)]:
 a=[q for q in c if int(q['i'])==i and abs(float(q['dia'])-d)<1e-6 and abs(float(q['uy']))==1]
 assert len(a)==n
 for v in range(n):
  theta=p0+step*v
  item,=[q for q in a if abs((float(q['angle'])-theta+180)%360-180)<.01]
  out.append(dict(index=i,dia=d,PCD=item['pcd'],nominal_deg=theta,x=item['x'],z=item['z'],startY=item['y0'],endY=item['y1'],face=item['j']))
def put(n,rows):
 with (base/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
put('pattern.csv',out)
M=[]
for n,t in scenes.items():
 for side in 'LR':
  o=t[side+'.OD'][9:12]*1000
  for i,h in enumerate(['L1','L4','G2_L1','G2_L4']):
   k=side+'.M'+str(i+1);l=side+'.'+h
   U=t['Body.hip_reference'][:9].reshape(3,3).T@scenes['E0']['Body.hip_reference'][:9].reshape(3,3)
   motor=(world(t,k)-o)@U;plate=(world(t,l)-o)@U
   y=motor[:,1];Y=plate[:,1]
   y0,y1=min(y),max(y);Y0,Y1=min(Y),max(Y)
   face=min([y0,y1],key=lambda u:min(abs(u-Y0),abs(u-Y1)))
   normal=1 if abs(face-Y0)<abs(face-Y1) else -1
   diff=min(abs(face-Y0),abs(face-Y1))
   dy=y1-y0-40
   dr=max(np.hypot(motor[:,0],motor[:,2]))-53
   a,b=t[k][:3],t[l][:3]
   M.append(dict(diff=diff,dy=dy,dr=dr,scene=n,k=k,h=l,originY=o[1],arm_y0=Y0,arm_y1=Y1,motor_y0=y0,motor_y1=y1,face=face,motion_signY=normal,body_Yx=U[0,1],body_Yy=U[1,1],body_Yz=U[2,1],rear_if_1mm=face-normal*46.200028,old_start_axis_y=a[1],arm_axis_y=b[1]))
assert len(M)==88 and max(r['diff'] for r in M)<.0001 and max(abs(r['dy']) for r in M)<1e-7 and max(abs(r['dr']) for r in M)<1e-5
assert [r['motion_signY'] for r in M]==[1,-1,-1,1]*22
put('host.csv',M)
inputs={k:r['sha256'] for k,r in s.items() if ('B_最终原生显示' in k or 'C_逐实例实测_' in k or k.endswith('.f32') and ('_L1' in k or '_L4' in k or 'joint_motor' in k or 'Body_' in k))}
inputs['D:/下载/joint motor.step']='53081DDA6B658D335CDD0239FF37F549FC382D89BBE9FB9F06E28BFE05F64AE2'
(base/'inputs.json').write_text(json.dumps(inputs,indent=2,ensure_ascii=False),encoding='utf-8')


