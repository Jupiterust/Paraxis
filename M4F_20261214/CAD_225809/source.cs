using System;

using System.IO;

using System.Diagnostics;

using System.Linq;

using System.Runtime.InteropServices;

using System.Runtime.InteropServices.ComTypes;

using System.Web.Script.Serialization;

using SolidWorks.Interop.sldworks;

using SolidWorks.Interop.swconst;

public static class M4F {

 [DllImport("ole32.dll")]static extern int GetRunningObjectTable(uint r,out IRunningObjectTable table);

 [DllImport("ole32.dll")]static extern int CreateBindCtx(uint r,out IBindCtx context);

 static ISldWorks Owned(){

 var proc=Process.Start(new ProcessStartInfo(@"E:\Apps\Solidwork\SOLIDWORKS\sldworks.exe","/r"){UseShellExecute=false,WindowStyle=ProcessWindowStyle.Hidden});

 Log("new_process",proc.Id);

 var t=Stopwatch.StartNew();

 while(t.Elapsed.TotalSeconds<115 && !proc.HasExited){

 System.Threading.Thread.Sleep(1200);

 IRunningObjectTable table; IBindCtx ctx; GetRunningObjectTable(0,out table);CreateBindCtx(0,out ctx);

 IEnumMoniker it;table.EnumRunning(out it);var m=new IMoniker[1];

 while(it.Next(1,m,IntPtr.Zero)==0){

 string s; try{m[0].GetDisplayName(ctx,null,out s);}catch{continue;}

 if(!s.EndsWith("SolidWorks_PID_"+proc.Id,StringComparison.OrdinalIgnoreCase))continue;

 object o;table.GetObject(m[0],out o);var app=(ISldWorks)o;

 if(app.GetProcessID()==proc.Id)return app;

 }

 }

 throw new Exception("new SW unavailable");

 }

 static JavaScriptSerializer json = new JavaScriptSerializer {MaxJsonLength=int.MaxValue};

 static string ledger;

 static void Log(string op,object x){File.AppendAllText(ledger,json.Serialize(new {time=DateTimeOffset.Now.ToString("o"),op=op,data=x})+"\n");}

 static void Check(bool ok,string why){if(!ok)throw new Exception(why);}

 static bool Same(string a,string b){return string.Equals(a,b,StringComparison.OrdinalIgnoreCase);}

static ISldWorks sw;static IMathUtility mu; static IModeler mo;

 static string path,root;

 const double L=315.706430880232, mm=0.001;

 const string tpl=@"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\";

 const string db=@"E:\Apps\Solidwork\SOLIDWORKS\lang\english\sldmaterials\solidworks materials.sldmat";

 static string[] ids={"Tube","Seat","Ball","Race","Pin","Collar","Crank","Keeper","Clip","Bond","Base"};

 static string[] materials={"6061-T6 (SS)","AISI 1045 Steel, cold drawn","Carbon_30g3_per_m","GE4_pair_of_races_mass_only","Bond_trial"};

 static int[] mat={2,0,3,3,1,1,0,1,1,4,0};

 static string F(int i){return Path.Combine(path,"D_"+ids[i]+".SLDPRT");}

 static MathTransform T(double[] arr){return (MathTransform)mu.CreateTransform(arr);}

 static IBody2 cyl(double r,double a,double b,bool x=false){

  return (IBody2)mo.CreateBodyFromCyl(new double[]{x?a*mm:0,0,x?0:a*mm,x?1:0,0,x?0:1,r*mm,(b-a)*mm});

 }

 static IBody2 box(double x1,double x2,double y1,double y2,double z1,double z2){

 var b=mo.CreateBodyFromBox3(new double[]{0,0,0,0,0,1,(x2-x1)*mm,(y2-y1)*mm,(z2-z1)*mm});

 var p=(double[])b.GetMassProperties(1);

 Check(b.ApplyTransform(T(new double[]{1,0,0,0,1,0,0,0,1,(x1+x2)*mm/2-p[0],(y1+y2)*mm/2-p[1],(z1+z2)*mm/2-p[2],1,0,0,0})),"box");

 return b;

 }

 static IBody2 op(IBody2 a,IBody2 b,bool add=false){

 int err;var r=a.Operations2((int)(add?swBodyOperationType_e.SWBODYADD:swBodyOperationType_e.SWBODYCUT),b,out err) as object[];

 Check(err==0&&r!=null&&r.Length==1,"boolean "+err+" n "+(r==null?-1:r.Length));return (IBody2)r[0];

 }

 static IBody2 ring(double r,double h,double a,double b,bool x=false){return op(cyl(r,a,b,x),cyl(h,a-1,b+1,x));}

 static IBody2 shift(IBody2 b,double x){

 Check(b.ApplyTransform(T(new double[]{1,0,0,0,1,0,0,0,1,x*mm,0,0,1,0,0,0})),"shift");return b;}


 static IBody2 rod(double x,double y,double z,double u,double v,double w,double r,double l){
 return (IBody2)mo.CreateBodyFromCyl(new double[]{x*mm,y*mm,z*mm,u,v,w,r*mm,l*mm});}
 static IBody2 Y(double r,double a,double b){return rod(0,a,0,0,1,0,r,b-a);}
 static IBody2 X(double r,double a,double b){return rod(a,0,14,1,0,0,r,b-a);}
 static IBody2 socket(double r,double a,double b){return rod(-.47509462180514683*a,0,.879934713675864*a,-.47509462180514683,0,.879934713675864,r,b-a);}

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
 static IBody2 body(string tag){
 switch(tag){
 case "E_CPE":{
 var h=rod(0.0,0.0,-2.0,0.0,0.0,1.0,6,242.8804573070513);
h=op(h,rod(-1.4655869832525985,0.0,226.51955510831675,0.7327934916262993,0.0,0.6804510993672779,6,42.2099463490856),true);
h=op(h,rod(28.0,0.0,251.8804573070513,0.0,0.0,1.0,6,174),true);
h=op(h,rod(29.4655869832526,0.0,422.51955510831675,-0.7327934916262993,0.0,0.6804510993672779,6,42.2099463490856),true);
h=op(h,rod(0.0,0.0,436.8804573070513,0.0,0.0,1.0,6,56.97730959280182),true);
h=op(h,rod(1.4655869832525985,0.0,226.51955510831675,-0.7327934916262993,0.0,0.6804510993672779,6,42.2099463490856),true);
h=op(h,rod(-28.0,0.0,251.8804573070513,0.0,0.0,1.0,6,174),true);
h=op(h,rod(-29.4655869832526,0.0,422.51955510831675,0.7327934916262993,0.0,0.6804510993672779,6,42.2099463490856),true);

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
 case "E_pitch":return op(op(Y(5,-25.7,25.7),Y(6.6,25.7,27.7),true),Y(3,-28,29));
 case "E_carrier":{
 var h=op(Y(7.5,-15.4,15.4),box(-6,6,-6,6,0,14),true);
 h=op(h,X(7,-10,10),true);
 return op(op(h,Y(5,-17,17)),X(5,-11,11));}
 case "E_rollb":return op(op(X(5,.1,10.9),X(6.5,10,10.9),true),X(4.02,-1,12));
 case "E_roll":return op(op(X(4,-21.1,21.1),X(5.8,21.1,23.1),true),X(2,-22,24));
 case "E_footplate":{
 var h=box(-150,30,-50,50,-50,-42);
 foreach(double x in new[]{-148.5,-106.5,-64.5})foreach(double y in new[]{-48.5,1.0})
 h=op(h,box(x,x+40,y,y+47.5,-48.6,-40));
 h=op(h,box(22.5,28.5,-48.5,48.5,-48.6,-40));
 foreach(int i in new[]{-1,1}){
 double y=i*14;
 h=op(h,box(-22,22,y-3.8,y+3.8,-48.6,-40));
 double u=i*44;
 h=op(h,box(-22,22,u-4.5,u+4.5,-48.6,-40));}
 
 foreach(int k in new[]{-1,1}){
 double a=16*k-5,b=a+10;
 h=op(h,box(a,b,-8,8,-43,14),true);
 h=op(h,X(8,a,b),true);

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
 case "E_bridge_cross":return cyl(3,16,104);
 default:throw new Exception(tag);
 }}
 static void Save(IModelDoc2 d,string f,bool cp=false){

 int e=0,w=0;d.ClearSelection2(true);d.ShowNamedView2("*Isometric",7);d.ViewZoomtofit2();

 bool ok=d.Extension.SaveAs(f,0,cp?3:1,null,ref e,ref w);

 Log("save",new{f,e,w,ok});Check(ok&&e==0&&File.Exists(f),"save "+f);}

 static void Add(IModelDoc2 d,string id,string role,double[] q){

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

 static void Probe(IModelDoc2 d,string stage){

 var a=(IAssemblyDoc)d; d.ForceRebuild3(false);

 var nodes=(object[])a.GetComponents(true);

 Check(nodes.Length==77,"count");

 foreach(var group in nodes.Cast<IComponent2>().GroupBy(c=>c.GetPathName())){

 var c=group.First();IModelDoc2 doc=(IModelDoc2)c.GetModelDoc2();

 var item=(IMassProperty)doc.Extension.CreateMassProperty();item.UseSystemUnits=true;

 string id=Path.GetFileNameWithoutExtension(c.GetPathName());

 var meshfile=Path.Combine(path,id+".mesh.json");

 if(!File.Exists(meshfile)){

 var tri=(float[])((IPartDoc)doc).GetTessTriangles(true);

 File.WriteAllText(meshfile,json.Serialize(tri.Select(x=>Math.Round(x*1000,6)).ToArray()));}

 Log("item",new{stage,id,n=group.Count(),g=item.Mass*1000,mm3=item.Volume*1e9,ov=item.UserAssigned});}

 Log("regen",new{stage,status=d.Extension.NeedsRebuild2});

 var mp=(IMassProperty)d.Extension.CreateMassProperty();mp.UseSystemUnits=true;

 Log("mass",new{stage,n=nodes.Length,g=mp.Mass*1000,vol=mp.Volume*1e9,center_m=mp.CenterOfMass});

 foreach(IComponent2 c in nodes){

 Log("readback",new{stage,name=c.Name2,file=c.GetPathName(),fix=c.IsFixed(),tr=c.Transform2.ArrayData});

 Check(!c.IsSuppressed()&&c.IsFixed()&&c.GetPathName().StartsWith(path,StringComparison.OrdinalIgnoreCase),"link");}

 var mgr=a.InterferenceDetectionManager;mgr.TreatCoincidenceAsInterference=false;

 try{var hits=mgr.GetInterferences() as object[];Log("hits",new{stage,n=hits==null?0:hits.Length});

 if(hits!=null)foreach(IInterference hit in hits)Log("overlap",new{stage,pair=((object[])hit.Components).Cast<IComponent2>().Select(x=>x.Name2).ToArray(),mm3=hit.Volume*1e9});}

 finally{mgr.Done();}

 }

 static string Asm(string name){

 Log("assembly",name);

 var d=(IModelDoc2)sw.NewDocument(tpl+"Assembly.ASMDOT",0,0,0);

 int err=0;sw.ActivateDoc3(d.GetTitle(),false,1,ref err);((IModelView)d.ActiveView).EnableGraphicsUpdate=false;

 foreach(string line in File.ReadAllLines(Path.Combine(root,"r_"+name+".tsv"))){

 string[] v=line.Split('\t');

 Add(d,(v[0].StartsWith("E_")?"F_":"")+v[0],v[1],v.Skip(2).Select(x=>double.Parse(x,System.Globalization.CultureInfo.InvariantCulture)).ToArray());}

 ((IModelView)d.ActiveView).EnableGraphicsUpdate=true;d.ForceRebuild3(false);string f=Path.Combine(path,"M4F_"+name+".SLDASM");Save(d,f);

 if(name=="F0_L"||name=="S1_R")Save(d,Path.Combine(path,"M4F_"+name+".STEP"),true);

 return f;}

 static bool Safe(){

 var docs=sw.GetDocuments() as object[];

 return docs==null||docs.Cast<IModelDoc2>().All(x=>x.GetPathName()==""||x.GetPathName().StartsWith(path,StringComparison.OrdinalIgnoreCase));}

 public static void Go(string folder){

 root=folder;path=Path.Combine(root,"CAD_"+DateTime.Now.ToString("HHmmss"));

 Check(!Directory.Exists(path),"existing"); Directory.CreateDirectory(path);

 ledger=Path.Combine(path,"events.jsonl");Console.WriteLine(path);File.Copy(Path.Combine(root,"make.cs"),Path.Combine(path,"source.cs"));

 try{

 sw=Owned();Check(sw.GetDocumentCount()==0,"not blank");mo=(IModeler)sw.GetModeler();mu=(IMathUtility)sw.GetMathUtility();

 sw.CommandInProgress=true;sw.DocumentVisible(false,1);


 foreach(var tag in new[]{"E_CPE","E_collar","E_bolt","E_pcap","E_rcap","E_pin","E_bridge_cross","E_carrier","E_case","E_crank","E_flange","E_footplate","E_lock","E_retain","E_washer","E_pitch","E_portal","E_roll","E_rollb","E_shaft","E_support"}){
 Log("start",tag);
 var m=(IModelDoc2)sw.NewDocument(tpl+"Part.PRTDOT",0,0,0);
 var p=(IPartDoc)m;
 var f=(IFeature)p.CreateFeatureFromBody3(body(tag),false,0);
 Check(f!=null,tag);f.Name=tag;
 int k=new[]{"E_pcap","E_rcap","E_pin","E_shaft","E_pitch","E_roll","E_lock","E_retain","E_washer","E_bolt"}.Contains(tag)?1:0;
 bool plastic=tag=="E_flange"||tag=="E_rollb";
 if(!plastic){p.SetMaterialPropertyName2("",db,materials[k]);string dbn="";Check(p.GetMaterialPropertyName2("",out dbn)==materials[k],"metal");}
 m.Extension.get_CustomPropertyManager("").Add3("Scope",30,"M4F candidate. No production release. "+(plastic?"Density trial 1460":"Nominal metal"),1);
 m.MaterialPropertyValues=plastic?new double[]{1,.66,.16,.3,.7,.3,.3,0,0}:k==1?new double[]{.34,.44,.55,.3,.7,.3,.3,0,0}:new double[]{.12,.59,.65,.3,.7,.3,.3,0,0};
 m.ForceRebuild3(false);
 var mp=(IMassProperty)m.Extension.CreateMassProperty();mp.UseSystemUnits=true;
 if(plastic){mp.OverrideMass=true;Check(mp.SetOverrideMassValue(mp.Volume*1460,1,null),tag);}
 Log("part",new{tag,vol=mp.Volume*1e9,rho=plastic?1460:k==1?7850:2700});
 Save(m,Path.Combine(path,"F_"+tag+".SLDPRT"));}
 foreach(string h in File.ReadAllLines(Path.Combine(root,"copy.tsv"))){

 string[] v=h.Split('\t');string dest=Path.Combine(path,v[0]);

 File.Copy(Path.Combine(Directory.GetParent(root).FullName,v[1]),dest);

 using(var sha=System.Security.Cryptography.SHA256.Create()){

 Check(BitConverter.ToString(sha.ComputeHash(File.ReadAllBytes(dest))).Replace("-","")==v[2],"copy hash");}

 int er=0,wa=0;var doc=(IModelDoc2)sw.OpenDoc6(dest,1,3,"",ref er,ref wa);

 Log("host",new{dest,er,wa});Check(doc!=null&&er==0&&doc.IsOpenedReadOnly(),"host open");}

 sw.DocumentVisible(true,1);var files=new[]{Asm("F0_L"),Asm("S1_R"),Asm("F0_R")};

 Check(Safe(),"scope");sw.CloseAllDocuments(true);

 foreach(var file in files){

 int e=0,w=0;var d=(IModelDoc2)sw.OpenDoc6(file,2,3,"",ref e,ref w);

 Log("reopen",new{file,e,w});Check(d!=null&&e==0,"open");

 Probe(d,Path.GetFileName(file));}

 Log("done",true);

 }catch(Exception ex){Log("error",ex.ToString());throw;}

 finally{if(sw!=null){sw.DocumentVisible(true,1);sw.DocumentVisible(true,2);sw.CommandInProgress=false;if(Safe()){sw.CloseAllDocuments(true);sw.ExitApp();Log("exit",true);}}}

 }

}

