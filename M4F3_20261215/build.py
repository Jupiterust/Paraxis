from pathlib import Path
import hashlib,json,numpy as np
d=Path(__file__).resolve().parent
f=d.parent/'M4F_followup_20261215'
assert __debug__
checked={}
for row in (f/'SHA256.txt').read_text().splitlines():
 h,n=row.split('  ',1)
 assert hashlib.sha256((f/n).read_bytes()).hexdigest().upper()==h
 checked[n]=h
assert len(checked)==97
def src(n):return (f/n).read_text('utf-8-sig')
for n in ['geometry.json','J_inputs.json','copy.tsv']:(d/n).write_bytes((f/n).read_bytes())
for pose in ['F0_L','F0_R','S1_L','S1_R']:
 n='r_'+pose+'.tsv';lines=[]
 for line in src(n).splitlines():
  tag,t,*q=line.split('\t')
  if tag=='E_bolt':
   a=np.array(q,float)
   for sign in (-1,1):
    v=a.copy();v[9:12]+=a[3:6]*sign*.0064
    lines.append('\t'.join([tag,t+str(sign)]+[str(r) for r in v]))
  else:lines.append(line)
 assert len(lines)==79
 (d/n).write_text('\n'.join(lines)+'\n')
s=src('make.cs').replace('M4F2','M4F3').replace('"G_"','"H_"').replace('nodes.Length==75','nodes.Length==79')
s=s.replace('return op(f,shift(cyl(5.5,-8,8),24));','''return op(f,shift(flat(6.015,4.565,-8,8),24));}
 static IBody2 flat(double r,double a,double p,double q){
 var h=cyl(r,p,q);
 h=op(h,box(-9,9,a,9,p-1,q+1));
 return op(h,box(-9,9,-9,-a,p-1,q+1));''')
s=s[:s.index(' case "E_shaft":')]+''' case "E_shaft":{
 var h=op(cyl(6.8,-10,-6.6),flat(6,4.55,-6.6,6.86),true);
 h=op(h,cyl(4.5,6.86,33),true);
 h=op(h,cyl(2.5,-11,34));
 return op(h,cyl(2.85,-11,22.5));}
 case "E_washer":return ring(6.8,4.56,6.91,8.91);
 case "E_retain":{
 // M5 envelope with an integral enlarged head, no thread helix
 var h=op(cyl(2.5,25,33.1),cyl(6.7,33.1,35.1),true);
 return op(h,box(-3,3,-.65,.65,34.15,36));}
 case "E_case":{
 var h=op(cyl(10.8,0,16),cyl(6.95,5.9,17));
 h=op(h,cyl(9.3,9.2,17));
 h=op(h,box(-15.65,-9.65,-6.5,6.5,2,49),true);
 foreach(int j in new[]{25,43}){
 h=op(h,box(-15.65,-9.65,-13.915,13.915,j,j+6),true);
 foreach(int k in new[]{-1,1}){
 double c=11.765*k;
 h=op(h,box(-13,-7.25,c-2.15,c+2.15,j,j+6),true);
 h=op(h,rod(-17,k*6.4,j+3,1,0,0,1.51,9));}}
 return h;}
 case "E_bolt":{
 var h=op(cyl(1.5,-15.65,-3.65,true),cyl(2.7,-18.05,-15.65,true),true);
 return op(h,box(-19,-17.25,-1.8,1.8,-.45,.45));}
 case "E_support":{
 var h=op(cyl(7.4,0,6),box(-9.65,-1.8,-9.6,9.6,0,6),true);
 foreach(int k in new[]{-1,1})h=op(h,rod(-11,6.4*k,3,1,0,0,1.5,8.2));
 return op(h,cyl(4.53,-1,7));}
 case "E_bridge_cross":return ring(3,2.2,16,104);
 '''+s[s.index('default:throw new Exception(tag);'):]
(d/'make.cs').write_text(s)
(d/'make.ps1').write_text(src('make.ps1').replace(f.name,d.name).replace('M4F2','M4F3'))
print('F2',len(checked),'F3',len(lines))

