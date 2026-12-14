using System;
using System.IO;
using System.Diagnostics;
using System.Linq;
using System.Runtime.InteropServices;
using System.Runtime.InteropServices.ComTypes;
using System.Web.Script.Serialization;
using SolidWorks.Interop.sldworks;
using SolidWorks.Interop.swconst;
public static class M4C {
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
 static string[] ids={"Tube","Seat","Ball","Race","Pin","Collar","Ear","Keeper","Clip","Bond"};
 static string[] materials={"6061-T6 (SS)","AISI 1045 Steel, cold drawn","Carbon_30g3_per_m","GE4_pair_of_races_mass_only","Bond_trial"};
 static int[] mat={2,0,3,3,1,1,0,0,1,4};
 static string F(int i){return Path.Combine(path,"C12R_"+ids[i]+".SLDPRT");}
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
 static IBody2 body(int i){
 switch(i){
 case 0:return ring(6,5.5,13,L-13,true);
 case 1:
 var head=op(cyl(8,-2,2),box(6.5,11.5,-4.5,4.5,-2,2),true);
 head=op(op(head,cyl(5.4,-3,3)),cyl(6,-1.5,3));
 head=op(head,cyl(6,11.5,13,true),true);
 return op(head,ring(5.35,4.55,13,29,true),true);
 case 4:
 var pin=cyl(2,-8,8);
 foreach(int k in new[]{-1,1})pin=op(pin,ring(3,1.7,k*7.15-.30,k*7.15+.30));
 return pin;
 case 5:return ring(2.6,2,-1.05,1.05);
 case 6:return op(op(cyl(4.75,-1,1),box(-7.5,0,-4.75,4.75,-1,1),true),cyl(2,-2,2));
 case 7:return ring(6,5.4,1.5,2);
 case 8:return op(ring(3.4,1.725,-.25,.25),box(0,4,-1.45,1.45,-1,1));
 case 9:return ring(5.5,5.35,13,29,true);
 default:throw new Exception("invalid");
 }}
 static IFeature Find(IModelDoc2 d,string kind){
 var f=(IFeature)d.FirstFeature();while(f!=null&&f.GetTypeName2()!=kind)f=(IFeature)f.GetNextFeature();return f;}
 static IFeature Sphere(IModelDoc2 d,bool inner){
 var sk=d.SketchManager;Check(Find(d,"RefPlane").Select2(false,0),"plane");sk.InsertSketch(true);sk.AddToDB=true;
 double r=inner?.004:.00402,h=inner?.0025:.0015,o=inner?.002:.006,t=Math.Sqrt(r*r-h*h);
 sk.CreateCenterLine(0,-.008,0,0,.008,0);
 sk.CreateLine(o,-h,0,t,-h,0);sk.Create3PointArc(t,-h,0,t,h,0,r,0,0);sk.CreateLine(t,h,0,o,h,0);sk.CreateLine(o,h,0,o,-h,0);
 sk.AddToDB=false;sk.InsertSketch(true);d.ClearSelection2(true);
 Check(Find(d,"ProfileFeature").Select2(false,0),"sketch");
 return (IFeature)d.FeatureManager.FeatureRevolve2(true,true,false,false,false,false,0,0,Math.PI*2,0,false,false,0,0,0,0,0,true,true,true);
 }
 static void Save(IModelDoc2 d,string f,bool cp=false){
 int e=0,w=0;d.ClearSelection2(true);d.ShowNamedView2("*Isometric",7);d.ViewZoomtofit2();
 bool ok=d.Extension.SaveAs(f,0,cp?3:1,null,ref e,ref w);
 Log("save",new{f,e,w,ok});Check(ok&&e==0&&File.Exists(f),"save "+f);}
 static int spin=0;
 static void Part(int i){
 Log("part_start",i);
 IModelDoc2 d=(IModelDoc2)sw.NewDocument(tpl+"Part.PRTDOT",0,0,0);
 var p=(IPartDoc)d;
 IFeature ff=i==2||i==3?Sphere(d,i==2):(IFeature)p.CreateFeatureFromBody3(body(i),false,0);
 Check(ff!=null,"feature "+i);ff.Name=ids[i]+"_M4C";
 int k=mat[i];string m=materials[k];
 if(i==2||i==3){
 var b=(IBody2)((object[])p.GetBodies2(0,false))[0];
 var ax=((object[])b.GetFaces()).Cast<IFace2>().Select(f=>(ISurface)f.GetSurface()).First(f=>f.IsCylinder());
 var cp=(double[])ax.CylinderParams;
 int idx=Array.FindIndex(cp,3,3,x=>Math.Abs(x)>.999999)-3;Check(idx>=0,"axis");Log("axis",new{i,cp,idx});
 if(i==2)spin=idx;else Check(spin==idx,"axis mismatch");}
 string used=m;
 if(k<2){p.SetMaterialPropertyName2("",db,m); string dbn="";used=p.GetMaterialPropertyName2("",out dbn);Check(used==m,"metal");}
 else{
 double rho=(new double[]{0,0,1677.3547045858884,8575.764378871701,1200})[k];
 int pref=(int)swUserPreferenceDoubleValue_e.swMaterialPropertyDensity;
 bool ok=d.SetUserPreferenceDoubleValue(pref,rho);
 double got=d.GetUserPreferenceDoubleValue(pref);
 Log("density",new{i,rho,ok,got});
 d.Extension.get_CustomPropertyManager("").Add3("DensityBasis",30,m,1);
 }
  int rgb=(new[]{0x23323e,0x118899,0xafbbc1,0x505d6c,0xc9d1da,0xcf9739,0x50759e,0xffaf36,0x414050,0xdaca54})[i];
 d.MaterialPropertyValues=new double[]{(rgb>>16)/255.0,((rgb>>8)&255)/255.0,(rgb&255)/255.0,.3,.75,.35,.3,0,0};
 d.Extension.get_CustomPropertyManager("").Add3("Scope",30,"M4C nominal prototype only. No production release.",1);
 d.ForceRebuild3(false);var mp=(IMassProperty)d.Extension.CreateMassProperty();mp.UseSystemUnits=true;
 double vol=mp.Volume*1e9, gm=mp.Mass*1000;
 double nominal=vol*1e-6*(new double[]{2700,7850,1677.3547045858884,8575.764378871701,1200})[k];
 if(k>=2&&Math.Abs(gm-nominal)>0.000001){
 mp.OverrideMass=true;
 bool ov=mp.SetOverrideMassValue(nominal*.001,1,null);
 Log("override",new{i,ov,nominal});}
 Log("part",new{i,id=ids[i],material=used,mm3=vol,g=gm,nominal,center_m=mp.CenterOfMass});
 Save(d,F(i));
 }
 static double[] Pos(int i,int end,int s,double theta){
 double x=end==1?0:L;
 double z=s*(i==5?3.55:i==6?5.6:i==8?7.15:0);
 if(i==0||i==1||i==3||i==7||i==9)theta=0;
 double u=Math.Sin(theta),v=Math.Cos(theta);
 if(i==2||i==3){
 if(spin==1)return new double[]{v,0,-u,u,0,v,0,-1,0,x*mm,0,0,1,0,0,0};
 if(spin==0)return new double[]{u,0,v,0,1,0,-v,0,u,x*mm,0,0,1,0,0,0};
 return new double[]{v,0,-u,0,1,0,u,0,v,x*mm,0,0,1,0,0,0};}
 return new double[]{end*v,0,-end*u,0,end,0,u,0,v,(x+z*u)*mm,0,z*v*mm,1,0,0,0};}
 static void Add(IModelDoc2 d,int i,int end,int s,double theta){
 IAssemblyDoc a=(IAssemblyDoc)d;
 var c=(IComponent2)a.AddComponent5(F(i),0,"",false,"",0,0,0);Check(c!=null,"insert "+i);
 d.ClearSelection2(true);
 if(c.IsFixed()){Check(c.Select4(false,null,false),"select");a.UnfixComponent();}
 d.ClearSelection2(true);
 var q=Pos(i,end,s,theta);c.Transform2=T(q);
 Check(c.Select4(false,null,false),"fix select");a.FixComponent();d.ClearSelection2(true);
 var real=(double[])c.Transform2.ArrayData;
 Check(c.IsFixed()&&q.Zip(real,(l,h)=>Math.Abs(l-h)).Max()<1e-8,"placement "+i);
 Log("position",new{name=c.Name2,i,end,s,real});
 }
 static void Probe(IModelDoc2 d,string stage){
 var a=(IAssemblyDoc)d; d.ForceRebuild3(false);
 var nodes=(object[])a.GetComponents(true);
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
 static string Asm(double angle){
 string name="C12R_"+(angle==0?"Neutral":"Tilt"+angle);
 var d=(IModelDoc2)sw.NewDocument(tpl+"Assembly.ASMDOT",0,0,0);
 int err=0;sw.ActivateDoc3(d.GetTitle(),false,1,ref err);
 Log("assembly",name);
 Add(d,0,1,0,0);
 foreach(int end in new[]{1,-1})foreach(int i in new[]{1,2,3,4,5,6,7,8,9})
 foreach(int s in i==5||i==6||i==8?new[]{-1,1}:new[]{0})Add(d,i,end,s,angle*end*Math.PI/180);
 d.ForceRebuild3(false);string f=Path.Combine(path,name+".SLDASM");Save(d,f);
 if(angle==0)Save(d,Path.Combine(path,name+".STEP"),true);
 return f;
 }
 static bool Safe(){
 var docs=sw.GetDocuments() as object[];
 return docs==null||docs.Cast<IModelDoc2>().All(x=>x.GetPathName()==""||x.GetPathName().StartsWith(path,StringComparison.OrdinalIgnoreCase));}
 public static void Go(string folder){
 root=folder;path=Path.Combine(root,"CAD_"+DateTime.Now.ToString("HHmmss"));
 Check(!Directory.Exists(path),"existing"); Directory.CreateDirectory(path);
 ledger=Path.Combine(path,"events.jsonl");Console.WriteLine(path);
 try{
 sw=Owned();Check(sw.GetDocumentCount()==0,"not blank");mo=(IModeler)sw.GetModeler();mu=(IMathUtility)sw.GetMathUtility();
 sw.CommandInProgress=true;
 for(int i=0;i<10;i++)Part(i);
 var files=new[]{Asm(0),Asm(16)};
 Check(Safe(),"scope");sw.CloseAllDocuments(true);
 foreach(var file in files){
 int e=0,w=0;var d=(IModelDoc2)sw.OpenDoc6(file,2,3,"",ref e,ref w);
 Log("reopen",new{file,e,w});Check(d!=null&&e==0,"open");
 Probe(d,Path.GetFileName(file));}
 Log("done",true);
 }catch(Exception ex){Log("error",ex.ToString());throw;}
 finally{if(sw!=null){sw.CommandInProgress=false;if(Safe()){sw.CloseAllDocuments(true);sw.ExitApp();Log("exit",true);}}}
 }
}
