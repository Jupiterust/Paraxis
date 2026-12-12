using System;using System.IO;using System.Diagnostics;using System.Text;using System.Linq;using System.Collections.Generic;using System.Globalization;using System.Runtime.InteropServices;using System.Web.Script.Serialization;using SolidWorks.Interop.sldworks;using SolidWorks.Interop.swconst;
public static class NativeE0{
 static ISldWorks sw;static IMathUtility mu;static IModeler mod;static JavaScriptSerializer ser=new JavaScriptSerializer();static string wd,parts,ledger;static int calls,pairs;static long start;
 static void Log(object r){byte[] data=new UTF8Encoding(false).GetBytes(ser.Serialize(r)+"\n");using(var f=new FileStream(ledger,FileMode.Append,FileAccess.Write,FileShare.Read)){f.Write(data,0,data.Length);f.Flush(true);}}
 static int Reserve(string what,bool pair=false){if((Stopwatch.GetTimestamp()-start)/(double)Stopwatch.Frequency>=28800||calls>=2000||pair&&pairs>=80)throw new Exception("budget");calls++;if(pair)pairs++;Log(new{ev="reserve",id=calls,tick=Stopwatch.GetTimestamp(),parent="B.E0",key=what,pair=pair});return calls;}
 static T K<T>(string s,Func<T> fn,bool pair=false){int id=Reserve(s,pair);try{T v=fn();Log(new{ev="end",id=id,tick=Stopwatch.GetTimestamp()});return v;}catch(Exception e){Log(new{ev="exception",id=id,tick=Stopwatch.GetTimestamp(),err=e.Message});throw;}}
 static void Need(bool ok,string message){if(!ok)throw new Exception(message);}
 static object[] Arr(object v){return v is Array?((Array)v).Cast<object>().ToArray():new object[0];}
 static double N(string s){return double.Parse(s,CultureInfo.InvariantCulture);}
 static IModelDoc2 New(string tmp){return K("New."+tmp,()=> (IModelDoc2)sw.NewDocument(@"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\"+tmp,0,0,0));}
 static void Save(IModelDoc2 d,string p){int e=0,w=0; bool ok=K("Save."+Path.GetFileName(p),()=>d.Extension.SaveAs(p,0,1,null,ref e,ref w));Need(ok&&e==0,"Save "+p+" "+e);}
 static void Shape(string name,List<string[]> rows){string f=Path.Combine(parts,name+".SLDPRT");if(File.Exists(f))return;
 var d=New("Part.PRTDOT");Need(d!=null,"New part");try{IBody2 b=null;
 foreach(var r in rows){double[] a=r.Skip(2).Select(N).ToArray();for(int i=0;i<3;i++)a[i]*=.001;a[6]*=.001;a[7]*=.001;
 var t=K(name+".cylinder",()=> (IBody2)mod.CreateBodyFromCyl(a));Need(t!=null,"cyl "+name);
 if(b==null){b=t;}else{int err=0;var res=Arr(K(name+".boolean",()=>b.Operations2((int)swBodyOperationType_e.SWBODYCUT,t,out err)));Need(err==0&&res.Length==1,"boolean "+name+" "+err);b=(IBody2)res[0];}}
 var ff=K(name+".feature",()=> (IFeature)((IPartDoc)d).CreateFeatureFromBody3(b,false,0));Need(ff!=null,"feature "+name);ff.Name=name;Save(d,f);
 }finally{sw.CloseDoc(d.GetTitle());}}
 static double[] Tf(double[] m,double[] x,bool offset){return Enumerable.Range(0,3).Select(i=>m[i]*x[0]+m[3+i]*x[1]+m[6+i]*x[2]+(offset?m[9+i]:0.0)).ToArray();}
 static Dictionary<string,object> WorldFaces(string key,IComponent2 c,double[] tr){
 var d=(IPartDoc)c.GetModelDoc2(); var bodies=Arr(K(key+".bodies",()=>d.GetBodies2(0,true))).Cast<IBody2>().ToArray();var ff=new List<object>();
 foreach(var b in bodies){var faces=Arr(K(key+".faces",()=>b.GetFaces())).Cast<IFace2>();foreach(var f in faces){
 var s=K(key+".surface",()=> (ISurface)f.GetSurface());if(s.IsCylinder()||s.IsPlane()){bool iscy=s.IsCylinder();var pars=(double[])(iscy?s.CylinderParams:s.PlaneParams);var p=Tf(tr,pars.Skip(iscy?0:3).Take(3).ToArray(),true);var axis=Tf(tr,pars.Skip(iscy?3:0).Take(3).ToArray(),false);
 ff.Add(new{kind=iscy?"cylinder":"plane",p_mm=p.Select(v=>v*1000).ToArray(),axis=axis,radius_mm=iscy?1000*pars[6]:0});}}}
 return new Dictionary<string,object>{{"transform_API",tr},{"faces",ff}};
 }
 [DllImport("ole32.dll")]static extern int GetRunningObjectTable(uint reserved,out System.Runtime.InteropServices.ComTypes.IRunningObjectTable rot);
 [DllImport("ole32.dll")]static extern int CreateBindCtx(uint reserved,out System.Runtime.InteropServices.ComTypes.IBindCtx ctx);
 static ISldWorks Connect(){System.Runtime.InteropServices.ComTypes.IRunningObjectTable rot;System.Runtime.InteropServices.ComTypes.IBindCtx ctx;GetRunningObjectTable(0,out rot);CreateBindCtx(0,out ctx);System.Runtime.InteropServices.ComTypes.IEnumMoniker it;rot.EnumRunning(out it);var m=new System.Runtime.InteropServices.ComTypes.IMoniker[1];while(it.Next(1,m,IntPtr.Zero)==0){string name;try{m[0].GetDisplayName(ctx,null,out name);}catch{continue;}if(name.EndsWith("SolidWorks_PID_20176",StringComparison.OrdinalIgnoreCase)){object obj;rot.GetObject(m[0],out obj);return (ISldWorks)obj;}}throw new Exception("PID-specific ROT name absent");}
 static void Run(){sw=Connect();Need(sw.GetProcessID()==20176,"不同会话");mu=(IMathUtility)sw.GetMathUtility();mod=(IModeler)sw.GetModeler();string f=Path.Combine(wd,"Native","Paraxis_O7P7_N16_W0.SLDASM");var d=(IModelDoc2)sw.GetOpenDocumentByName(f);var a=(IAssemblyDoc)d;
 var docs=Arr(K("dependencies.resolved",()=>sw.GetDocumentDependencies2(f,true,false,false)));
 var components=Arr(K("final native instances",()=>a.GetComponents(false))).Cast<IComponent2>().ToDictionary(c=>c.Name2);
 var names=ser.Deserialize<Dictionary<string,Dictionary<string,object>>>(File.ReadAllText(Path.Combine(wd,"B_实例原生读回.json")));
 var table=new Dictionary<string,object>();foreach(var p in names){var c=components[p.Value["component"].ToString()];var tr=K("final native transform "+p.Key,()=>(double[])c.Transform2.ArrayData);
 table[p.Key]=new{tf=tr,path=c.GetPathName(),suppression=c.GetSuppression(),fixed_pose=c.IsFixed()};}
 var additional=new List<object>();
 foreach(var side in new[]{"L.","R."}){foreach(var bb in new[]{"CPE","CPE_other"}){var x=components[names[side+"clamp2"]["component"].ToString()];var e=components[names[side+bb]["component"].ToString()];object p=null,q=null;double dist=K("final "+side+"clamp2--"+bb,()=>d.ClosestDistance(x,e,out p,out q),true);
 additional.Add(new{a=side+"clamp2",b=side+bb,distance_mm=dist*1000,p_m=p,q_m=q});}}
 File.WriteAllText(Path.Combine(wd,"B_同版定姿与原生引用终检.json"),ser.Serialize(new{file=f,config=d.ConfigurationManager.ActiveConfiguration.Name,dependencies=docs,components=table,additional=additional}));}public static string MainRun(string dir){wd=dir;parts=Path.Combine(wd,"Native","Parts");ledger=Path.Combine(wd,"B_流水.jsonl");var lines=File.ReadAllLines(ledger);var first=ser.Deserialize<Dictionary<string,object>>(lines[0]);start=Convert.ToInt64(first["tick"]);calls=lines.Count(l=>l.Contains("\"reserve\""));pairs=lines.Count(l=>l.Contains("\"pair\":true")&&l.Contains("\"reserve\""));ser.MaxJsonLength=Int32.MaxValue;
 try{Run();return "native geometry completed";}catch(Exception ex){Log(new{ev="pause",error=ex.ToString(),tick=Stopwatch.GetTimestamp(),kernel=calls,pairs=pairs});throw;}
 }
}