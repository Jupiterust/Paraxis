from pathlib import Path
import json,hashlib,csv
d=Path(__file__).parent
ref=d.parent/'M4C_20261214/CAD_212334'
s=(ref/'make.cs').read_text()
s=s.replace('M4C','M4D').replace('C12R_','D_').replace('"Ear","Keeper","Clip","Bond"','"Crank","Keeper","Clip","Bond","Base"').replace('2,0,3,3,1,1,0,0,1,4','2,0,3,3,1,1,0,1,1,4,0').replace('0xdaca54}', '0xdaca54,0x497eb2}')
s=s.replace('var head=op(cyl(8,-2,2)','var head=op(cyl(8,-2,2.58)').replace('head=op(head,cyl(6,11.5','head=op(head,cyl(6.35,1.52,2.08));\n head=op(head,cyl(6,11.5')
s=s.replace('static IBody2 body(int i){','''static IBody2 shift(IBody2 b,double x){
 Check(b.ApplyTransform(T(new double[]{1,0,0,0,1,0,0,0,1,x*mm,0,0,1,0,0,0})),"shift");return b;}
 static IBody2 fork(bool up){
 double len=up?10.8:10.5;
 IBody2 f=up?box(9.2,12.4,-4.75,4.75,-6.6,6.6):box(10,12,-5.5,5.5,-7.4,7.4);
 foreach(int k in new[]{-1,1}){
 double a=5.6*k-1,b=5.6*k+1;
 var ear=op(cyl(4.75,a,b),box(0,len,-4.75,4.75,a,b),true);
 f=op(f,ear,true);}
 f=op(f,cyl(2,-9,9));
 if(up){
 f=op(f,box(11,24,-5,5,.4,5.6),true);
 f=op(f,shift(cyl(6,.4,5.6),24),true);
 f=op(f,shift(cyl(3.5,-1,7),24));}
 return f;}
 static IBody2 body(int i){''')
s=s[:s.index(' case 5:return')]+''' case 5:return ring(2.6,2,-1,1);
 case 6:return fork(true);
 case 10:return fork(false);
 case 7:return op(ring(6.30,5.40,1.55,2.05),box(0,7,-.85,.85,1,3));
'''+s[s.index(' case 8:return'):]
s=s[:s.index(' static double[] Pos')]+''' static void Add(IModelDoc2 d,string id,string role,double[] q){
 IAssemblyDoc a=(IAssemblyDoc)d;
 var c=(IComponent2)a.AddComponent5(Path.Combine(path,id+".SLDPRT"),0,"",false,"",0,0,0);
 Check(c!=null,"insert "+id);
 d.ClearSelection2(true);
 if(c.IsFixed()){Check(c.Select4(false,null,false),"select");a.UnfixComponent();}
 d.ClearSelection2(true);c.Transform2=T(q);
 Check(c.Select4(false,null,false),"fix select");a.FixComponent();d.ClearSelection2(true);
 var real=(double[])c.Transform2.ArrayData;
 Check(c.IsFixed()&&q.Zip(real,(l,h)=>Math.Abs(l-h)).Max()<1e-8,"placement "+role);
 Log("position",new{name=c.Name2,id,role,real});
 }
''' +s[s.index(' static void Probe'):]
s=s.replace('var nodes=(object[])a.GetComponents(true);','''var nodes=(object[])a.GetComponents(true);
 Check(nodes.Length==68,"count");
 foreach(var group in nodes.Cast<IComponent2>().GroupBy(c=>c.GetPathName())){
 var c=group.First();IModelDoc2 doc=(IModelDoc2)c.GetModelDoc2();
 var item=(IMassProperty)doc.Extension.CreateMassProperty();item.UseSystemUnits=true;
 string id=Path.GetFileNameWithoutExtension(c.GetPathName());
 var meshfile=Path.Combine(path,id+".mesh.json");
 if(!File.Exists(meshfile)){
 var tri=(float[])((IPartDoc)doc).GetTessTriangles(true);
 File.WriteAllText(meshfile,json.Serialize(tri.Select(x=>Math.Round(x*1000,6)).ToArray()));}
 Log("item",new{stage,id,n=group.Count(),g=item.Mass*1000,mm3=item.Volume*1e9,ov=item.UserAssigned});}
 Log("regen",new{stage,status=d.Extension.NeedsRebuild2});''')
s=s[:s.index(' static string Asm')]+''' static string Asm(string name){
 Log("assembly",name);
 var d=(IModelDoc2)sw.NewDocument(tpl+"Assembly.ASMDOT",0,0,0);
 int err=0;sw.ActivateDoc3(d.GetTitle(),false,1,ref err);
 foreach(string line in File.ReadAllLines(Path.Combine(root,name+".tsv"))){
 string[] v=line.Split('\\t');
 Add(d,v[0],v[1],v.Skip(2).Select(x=>double.Parse(x,System.Globalization.CultureInfo.InvariantCulture)).ToArray());}
 d.ForceRebuild3(false);string f=Path.Combine(path,"M4D_"+name+".SLDASM");Save(d,f);
 if(name=="F0_L"||name=="S1_R")Save(d,Path.Combine(path,"M4D_"+name+".STEP"),true);
 return f;}
''' +s[s.index(' static bool Safe'):]
s=s.replace('for(int i=0;i<10;i++)Part(i);','''for(int i=0;i<11;i++)Part(i);
 Check(spin==2,"ball axis");
 foreach(string h in File.ReadAllLines(Path.Combine(root,"copy.tsv"))){
 string[] v=h.Split('\\t');string dest=Path.Combine(path,v[0]);
 File.Copy(Path.Combine(Directory.GetParent(root).FullName,v[1]),dest);
 using(var sha=System.Security.Cryptography.SHA256.Create()){
 Check(BitConverter.ToString(sha.ComputeHash(File.ReadAllBytes(dest))).Replace("-","")==v[2],"copy hash");}
 int er=0,wa=0;var doc=(IModelDoc2)sw.OpenDoc6(dest,1,3,"",ref er,ref wa);
 Log("host",new{dest,er,wa});Check(doc!=null&&er==0&&doc.IsOpenedReadOnly(),"host open");}''').replace('new[]{Asm(0),Asm(16)}','new[]{Asm("F0_L"),Asm("S1_R"),Asm("F0_R")}')
s=s.replace('sw.CommandInProgress=true;','sw.CommandInProgress=true;sw.DocumentVisible(false,1);sw.DocumentVisible(false,2);').replace('sw.CommandInProgress=false;','sw.DocumentVisible(true,1);sw.DocumentVisible(true,2);sw.CommandInProgress=false;')
s=s.replace('sw.DocumentVisible(false,1);sw.DocumentVisible(false,2);','sw.DocumentVisible(false,1);').replace('var files=new[]{','sw.DocumentVisible(true,1);var files=new[]{')
s=s.replace('Console.WriteLine(path);','Console.WriteLine(path);File.Copy(Path.Combine(root,"make.cs"),Path.Combine(path,"source.cs"));')
(d/'make.cs').write_text(s)
(d/'make.ps1').write_text((ref/'make.ps1').read_text().replace("M4C","M4D"))
src={x['path']:x['sha256'] for x in csv.DictReader((d/'sources.csv').open(encoding='utf-8-sig'))}
(d/'copy.tsv').write_text(''.join(n+'\t'+p+'\t'+src[p]+'\n' for n,p in json.loads((d/'hosts.json').read_bytes()).items()),encoding='utf8')
