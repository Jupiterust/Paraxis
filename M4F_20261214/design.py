from pathlib import Path
import numpy as np,hashlib,json
d=Path(__file__).resolve().parent
e=d.parent/'M4E_20261214'
H={f:h for h,f in [r.split('  ',1) for r in (e/'SHA256.txt').read_text().splitlines()]}
used={}
def src(f):
 b=(e/f).read_bytes()
 assert hashlib.sha256(b).hexdigest().upper()==H[f],f
 used[f]=H[f];return b.decode('utf-8-sig')
for f in ('geometry.json','J_inputs.json','copy.tsv'):(d/f).write_text(src(f))
for f in ('BOM.csv','drive.csv','support.csv','web.csv','roll.csv','meter.json','REPORT.md','screen.py','view.py','contact_risk.csv'):src(f)
s=src('improved.cs').replace('\n\n','\n').replace('M4Er_','M4F_').replace('M4E','M4F').replace('"R_"','"F_"').replace('improved.cs','make.cs')
s=s[:s.index(' static IBody2 flat')]+'''
 static IBody2 fork(){
 var f=box(9.2,12.4,-4.75,4.75,-6.8,6.8);
 foreach(int k in new[]{-1,1}){
 double a=5.7*k-1.1,b=a+2.2;
 var ear=op(cyl(4.75,a,b),box(0,10.8,-4.75,4.75,a,b),true);
 f=op(f,ear,true);}
 f=op(f,cyl(2,-9,9));
 f=op(f,box(11,24,-5.5,5.5,.4,6.8),true);
 f=op(f,shift(cyl(9,-6.6,6.8),24),true);
 return op(f,shift(cyl(5.5,-8,8),24));}
''' +s[s.index(' static IBody2 body'):]
s=s.replace('return op(Y(5,-25.6,25.6),Y(3,-27,27));','return op(op(Y(5,-25.7,25.7),Y(6.6,25.7,27.7),true),Y(3,-28,29));').replace('return X(4,-21,21);','return op(op(X(4,-21.1,21.1),X(5.8,21.1,23.1),true),X(2,-22,24));')
s=s[:s.index(' foreach(int i in new[]{-1,1})foreach(int j')]+'''
 foreach(int j in new[]{-1,1}){
 double y=30*k+5.7*j;
 var ear=op(box(-4.75,4.75,y-1.1,y+1.1,-43,-30),rod(0,y-1.1,-30,0,1,0,4.75,2.2),true);
 h=op(h,ear,true);}
 h=op(h,rod(0,k*30-8,-30,0,1,0,2,16));}
 // 20 x 32 noncontact region. Keep skin under pockets, recess sole by 0.4
 h=op(h,box(-151,-130,-16,16,-51,-49.6));
 return op(h,X(4,-23,23));}
 case "E_pcap":return op(Y(3,-25.7,-17.7),Y(6.6,-27.7,-25.7),true);
 case "E_rcap":return op(X(2,-21.1,-14.1),X(5.8,-23.1,-21.1),true);
 case "E_pin":{
 var h=ring(2,.8,-8,8);
 foreach(int k in new[]{-1,1})h=op(h,ring(3,1.7,k*7.15-.30,k*7.15+.30));
 return h;}
 case "E_collar":return ring(2.6,2,-1.04,1.04);
 case "E_crank":return fork();
 case "E_shaft":{
 var h=op(cyl(6.3,-10,-6.6),cyl(5.5,-6.6,6.8),true);
 h=op(h,cyl(3.9,6.8,33),true);
 h=op(h,ring(5,3.55,6.9,7.8));
 h=op(h,ring(5,3.55,15.1,16));
 return op(h,cyl(2.2,-11,34));}
 case "E_washer":return ring(6,4,7.75,8.96);
 case "E_retain":return op(ring(5.6,3.6,15.10,15.96),box(0,7,-2.9,2.9,15,17));
 case "E_lock":return op(ring(6.5,3.6,6.90,7.75),box(0,7,-2.9,2.9,6,9));
 case "E_case":{
 var h=op(cyl(10.8,0,16),cyl(6.4,5.9,17));
 h=op(h,cyl(9.3,9.2,17));
 h=op(h,box(-16,-10,-5,5,2,49),true);
 foreach(int j in new[]{25,43})h=op(h,rod(-17,0,j+3,1,0,0,1.65,8));
 return h;}
 case "E_bolt":return op(cyl(1.5,-16,-5.5,true),cyl(2.75,-18.5,-16,true),true);
 case "E_support":{
 var h=op(cyl(8,0,6),box(-10,-6,-5,5,0,6),true);
 h=op(h,rod(-11,0,3,1,0,0,1.5,5.5));
 return op(h,cyl(3.93,-1,7));}
''' +s[s.index(' case "E_bridge_cross"'):]
s=s.replace('"E_base","E_bolt"','"E_collar","E_bolt","E_pcap","E_rcap","E_pin"').replace('int k=new[]{"E_shaft"','int k=new[]{"E_pcap","E_rcap","E_pin","E_shaft"')
s=s.replace('6.90,7.75','6.90,7.75')
N=None
for key in ('F0_L','F0_R','S1_L','S1_R'):
 rows=[]
 for line in src('r_'+key+'.tsv').splitlines():
  part,t,*vals=line.split('\t')
  if part in ('E_bolt','E_base'):continue
  r=line.replace('D_Pin\t','E_pin\t').replace('D_Collar\t','E_collar\t')
  rows.append(r)
  if t in ('pitch','roll'):rows.append(line.replace(part+'\t'+t,'E_'+t[0]+'cap\t'+t[0]+'cap'))
  if part=='E_support':
   q=np.array(vals,float);q[9:12]+=q[6:9]*.003
   rows.append('\t'.join(['E_bolt',t+'_bolt',*map(str,q)]))
 assert N==None or N==len(rows);N=len(rows)
 (d/('r_'+key+'.tsv')).write_text('\n'.join(rows)+'\n')
s=s.replace('nodes.Length==81',f'nodes.Length=={N}')
(d/'make.cs').write_text(s)
(d/'make.ps1').write_text(src('improved.ps1').replace('M4E','M4F').replace('improved.cs','make.cs'))
(d/'copy.tsv').write_text('\n'.join(l for l in src('copy.tsv').splitlines() if not l.startswith(('D_Pin.','D_Collar.')))+'\n')
(d/'input.json').write_text(json.dumps(used,indent=2))
print(N)
