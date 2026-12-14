from pathlib import Path
import json,hashlib,csv,numpy as np
d=Path(__file__).resolve().parent
w=d.parent/'M4D_20261214'
check={n:x for x,n in [r.split('  ',1) for r in (w/'SHA256.txt').read_text().splitlines()]}
def sha(b):return hashlib.sha256(b).hexdigest().upper()
def read(f):
 b=(w/f).read_bytes();assert sha(b)==check[f],f
 return b.decode('utf-8-sig')
ctx='F0F1_resume04/run/G0/context.json'
b=(w.parent/ctx).read_bytes()
assert sha(b)==next(r['sha256'] for r in csv.DictReader(read('sources.csv').splitlines()) if r['path']==ctx)
stock=json.loads(b)['seeds']['L']['stock']
(d/'geometry.json').write_bytes(read('geometry.json').encode())
cp=stock['CPE']+stock['CPE_other'];cp[4][-1]-=42
cpe=''
for i,r in enumerate(cp):
 fn='rod('+','.join(map(str,r[2:]))+')'
 cpe+=('var h='+fn if not i else 'h=op(h,'+fn+',true)')+';\n'
copies=set();tags=set()
for key in ('F0_L','F0_R','S1_L','S1_R'):
 raw={};rows=[]
 for line in read(key+'.tsv').splitlines():
  n,t,*q=line.split('\t');q=np.array(q,float)
  raw[t]=(n,q[:9].reshape(3,3).T,q[9:12]*1000)
 def put(n,t,M=np.eye(3),P=np.zeros(3)):
  assert np.linalg.det(M)>.999999999
  if n.startswith('E_'):tags.add(n)
  else:copies.add(n)
  rows.append('\t'.join(map(str,[n,t,*M.T.flatten(),*(P*.001),1,0,0,0])))
 for t,(n,M,P) in raw.items():
  if t in ('hub','wheel') or n.startswith('D_') and n not in ('D_Crank','D_Base'):put(n,t,M,P)
  if t in ('footplate','carrier','CPE','bridge_cross'):put('E_'+t,t,M,P)
  if t.endswith('_case') or t.endswith('_near') or t.endswith('_far'):put('E_case' if t.endswith('_case') else 'E_support',t,M,P)
  if n=='D_Crank':
   put('E_crank',t,M,P)
   for sub in ['shaft','lock']:
    put('E_'+sub,t[:3]+sub,M,P+24*M[:,0])
  if n=='D_Base':
   put('E_base',t,M,P)
   for i,y in enumerate([-8.5,8.5]):
    for j,z in enumerate([-5.5,5.5]):
     pos=P+M@[0,y,z]
     put('E_bolt',t[:3]+'bolt'+str(2*i+j),M,pos)
 put('E_portal','portal')
 put('E_pitch','pitch')
 for sg in (-1,1):
  put('E_flange','flange'+str(sg),np.diag([sg,sg,1]))
  put('E_rollb','rollb'+str(sg),raw['carrier'][1]@np.diag([sg,sg,1]))
 put('E_roll','roll',raw['carrier'][1])
 (d/(key+'.tsv')).write_text('\n'.join(rows)+'\n')
 print(key,len(rows))
(d/'copy.tsv').write_text(''.join(f'{n}.SLDPRT\t{w.name}/CAD_215320/{n}.SLDPRT\t{check["CAD_215320/"+n+".SLDPRT"]}\n' for n in sorted(copies)))
s=read('variant.cs').replace('M4D','M4E').replace('M4Eb_','M4E_').replace('variant.cs','make.cs').replace('variant.tsv','copy.tsv')
s=s[:s.index(' static IBody2 fork')]+r'''
 static IBody2 rod(double x,double y,double z,double u,double v,double w,double r,double l){
 return (IBody2)mo.CreateBodyFromCyl(new double[]{x*mm,y*mm,z*mm,u,v,w,r*mm,l*mm});}
 static IBody2 Y(double r,double a,double b){return rod(0,a,0,0,1,0,r,b-a);}
 static IBody2 X(double r,double a,double b){return rod(a,0,14,1,0,0,r,b-a);}
 static IBody2 socket(double r,double a,double b){return rod(-.47509462180514683*a,0,.879934713675864*a,-.47509462180514683,0,.879934713675864,r,b-a);}
 static IBody2 flat(double a,double b,double e){
 var f=cyl(5+e,a,b);
 foreach(int i in new[]{-1,1})f=op(f,box(i*6-2+e*i,i*6+2+e*i,-7,7,a-1,b+1));return f;}
 static IBody2 fork(bool up){
 IBody2 f=up?box(9.2,12.4,-4.75,4.75,-6.6,6.6):box(8.8,12,-11.5,11.5,-8.5,8.5);
 foreach(int k in new[]{-1,1}){
 double a=5.6*k-1,b=5.6*k+1;
 var ear=op(cyl(4.75,a,b),box(0,10.8,-4.75,4.75,a,b),true);
 f=op(f,ear,true);}
 f=op(f,cyl(2,-9,9));
 if(up){
 f=op(f,box(11,24,-5.5,5.5,.4,6.8),true);
 f=op(f,shift(cyl(7.8,.4,6.8),24),true);
 f=op(f,shift(flat(-1,8,.015),24));}
 else foreach(int k in new[]{-1,1})foreach(int j in new[]{-1,1})f=op(f,rod(8,k*8.5,j*5.5,1,0,0,1.50,6));
 return f;}
 static IBody2 body(string tag){
 switch(tag){
 case "E_CPE":{
 CPECODE
 return h;}
 case "E_portal":{
 var h=box(-19,5,-25.5,25.5,28,33);
 foreach(int k in new[]{-1,1}){
 double a=k*21-4.5,b=a+9;
 h=op(h,box(-5,5,a,b,0,30),true);
 h=op(h,Y(9,a,b),true);}
 h=op(h,Y(6,-27,27));
 h=op(h,socket(8.5,33,57),true);
 return op(h,socket(6.05,40,59));}
 case "E_flange":return op(op(Y(6,15.5,25.5),Y(9,15.5,16.5),true),Y(5.02,14,27));
 case "E_pitch":return op(Y(5,-25.6,25.6),Y(3,-27,27));
 case "E_carrier":{
 var h=op(Y(7.5,-15.4,15.4),box(-6,6,-6,6,0,14),true);
 h=op(h,X(7,-10,10),true);
 return op(op(h,Y(5,-17,17)),X(5,-11,11));}
 case "E_rollb":return op(op(X(5,.1,10.9),X(6.5,10,10.9),true),X(4.02,-1,12));
 case "E_roll":return X(4,-16,16);
 case "E_footplate":{
 var h=box(-150,30,-50,50,-50,-42);
 foreach(int k in new[]{-1,1}){
 double a=13.5*k-2.5,b=a+5;
 h=op(h,box(a,b,-6,6,-43,14),true);
 h=op(h,X(6.8,a,b),true);
 foreach(int i in new[]{-1,1})foreach(int j in new[]{-1,1}){
 double x=i*8.5,y=k*30+j*5.5;
 h=op(h,rod(x,y,-51,0,0,1,1.65,10));
 h=op(h,rod(x,y,-51,0,0,1,3.1,4));}}
 return op(h,X(4,-18,18));}
 case "E_bolt":return op(cyl(1.5,9,17,true),cyl(2.75,17,19.8,true),true);
 case "E_crank":return fork(true);
 case "E_base":return fork(false);
 case "E_shaft":{
 var h=op(cyl(5.7,-10,.4),flat(.4,6.8,0),true);
 h=op(h,cyl(3.9,6.8,33),true);
 return op(h,ring(5,3.55,6.9,7.8));}
 case "E_lock":return op(ring(5.6,3.6,6.95,7.75),box(0,7,-2.9,2.9,6,9));
 case "E_case":{
 var h=op(cyl(10,0,16),cyl(5.8,5.9,17));
 return op(h,box(-14,-9,-4,4,2,49),true);}
 case "E_support":{
 var h=op(cyl(8,0,6),box(-9,-6,-4,4,0,6),true);
 return op(h,cyl(3.93,-1,7));}
 case "E_bridge_cross":return cyl(3,16,104);
 default:throw new Exception(tag);
 }}
'''.replace('CPECODE',cpe)+s[s.index(' static void Save('):s.index(' static int spin')]+s[s.index(' static void Add('):]
s=s.replace('nodes.Length==68','nodes.Length=='+str(len(rows)))
s=s[:s.index(' Add(d,v[0]==')]+' Add(d,v[0]'+s[s.index(',v[1],v.Skip'):]
s=s[:s.index(' for(int i=0;i<2;i++){')]+'''
 foreach(var tag in new[]{TAGS}){
 Log("start",tag);
 var m=(IModelDoc2)sw.NewDocument(tpl+"Part.PRTDOT",0,0,0);
 var p=(IPartDoc)m;
 var f=(IFeature)p.CreateFeatureFromBody3(body(tag),false,0);
 Check(f!=null,tag);f.Name=tag;
 int k=new[]{"E_shaft","E_pitch","E_roll","E_lock","E_bolt"}.Contains(tag)?1:0;
 bool plastic=tag=="E_flange"||tag=="E_rollb";
 if(!plastic){p.SetMaterialPropertyName2("",db,materials[k]);string dbn="";Check(p.GetMaterialPropertyName2("",out dbn)==materials[k],"metal");}
 m.Extension.get_CustomPropertyManager("").Add3("Scope",30,"M4E candidate. No production release. "+(plastic?"Density trial 1460":"Nominal metal"),1);
 m.MaterialPropertyValues=plastic?new double[]{1,.66,.16,.3,.7,.3,.3,0,0}:k==1?new double[]{.34,.44,.55,.3,.7,.3,.3,0,0}:new double[]{.12,.59,.65,.3,.7,.3,.3,0,0};
 m.ForceRebuild3(false);
 var mp=(IMassProperty)m.Extension.CreateMassProperty();mp.UseSystemUnits=true;
 if(plastic){mp.OverrideMass=true;Check(mp.SetOverrideMassValue(mp.Volume*1460,1,null),tag);}
 Log("part",new{tag,vol=mp.Volume*1e9,rho=plastic?1460:k==1?7850:2700});
 Save(m,Path.Combine(path,tag+".SLDPRT"));}
'''.replace('TAGS',','.join(map(json.dumps,sorted(tags))))+s[s.index(' foreach(string h in File.ReadAllLines'):]
(d/'make.cs').write_text(s)
(d/'make.ps1').write_text(read('variant.ps1').replace('variant.cs','make.cs').replace('M4D','M4E'))
print(sorted(tags),len(copies))

