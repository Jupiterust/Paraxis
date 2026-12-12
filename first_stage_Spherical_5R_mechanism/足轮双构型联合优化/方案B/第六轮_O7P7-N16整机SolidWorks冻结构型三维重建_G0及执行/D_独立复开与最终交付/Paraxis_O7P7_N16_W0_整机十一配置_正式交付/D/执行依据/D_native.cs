using System;
using System.IO;
using System.Linq;
using System.Diagnostics;
using System.Globalization;
using System.Collections.Generic;
using System.Runtime.InteropServices;
using System.Web.Script.Serialization;
using System.Text;
using SolidWorks.Interop.sldworks;
public static class DNative {
 static ISldWorks sw;static string wd,nd,book,key,master;
 static JavaScriptSerializer j=new JavaScriptSerializer{MaxJsonLength=int.MaxValue,RecursionLimit=200};
 static long start;static int seq,n,cp,npair,allpairs;static int pid;
 static string Parent;
 static Dictionary<string,object> D(params object[] v){var d=new Dictionary<string,object>();for(int i=0;i<v.Length;i+=2)d.Add((string)v[i],v[i+1]);return d;}
 static void Need(bool ok,string s){if(!ok)throw new InvalidOperationException(s);}
 static void SaveJson(string path,object v){var text=j.Serialize(v);string tmp=path+".tmp";File.WriteAllText(tmp,text,new UTF8Encoding(false));if(File.Exists(path))File.Replace(tmp,path,null);else File.Move(tmp,path);}
 static void Write(object r){var b=new UTF8Encoding(false).GetBytes(j.Serialize(r)+"\n");using(var f=new FileStream(book,FileMode.Append,FileAccess.Write,FileShare.Read)){f.Write(b,0,b.Length);f.Flush(true);}}
 static int Reserve(string name,bool pair){long now=Stopwatch.GetTimestamp();if((now-start)/(double)Stopwatch.Frequency>=14400||n>=1200||(pair&&(npair>=8||allpairs>=88)))throw new InvalidOperationException("budget stop before "+name);int id=++seq;Write(D("event","reserve","id",id,"key",key,"parent",Parent,"op",name,"kernel",1,"pair",pair?1:0,"retry",0,"tick",now));n++;cp++;if(pair){npair++;allpairs++;}return id;}
 static T K<T>(string s,Func<T> f,bool pair=false){int id=Reserve(s,pair);try{var v=f();Write(D("event","end","id",id,"key",key,"tick",Stopwatch.GetTimestamp()));return v;}catch(Exception e){Write(D("event","exception","id",id,"key",key,"tick",Stopwatch.GetTimestamp(),"error",e.Message));throw;}}
 static object[] Arr(object o){return o is Array?((Array)o).Cast<object>().ToArray():new object[0];}
 static double Num(string s){return double.Parse(s,CultureInfo.InvariantCulture);}
 static double[] I(){return new[]{1.0,0,0,0,1,0,0,0,1,0,0,0,1,0,0,0};}
 [DllImport("ole32.dll")]static extern int GetRunningObjectTable(uint r,out System.Runtime.InteropServices.ComTypes.IRunningObjectTable rot);
 [DllImport("ole32.dll")]static extern int CreateBindCtx(uint r,out System.Runtime.InteropServices.ComTypes.IBindCtx ctx);
 static ISldWorks Connect(){System.Runtime.InteropServices.ComTypes.IRunningObjectTable rot;System.Runtime.InteropServices.ComTypes.IBindCtx ctx;GetRunningObjectTable(0,out rot);CreateBindCtx(0,out ctx);System.Runtime.InteropServices.ComTypes.IEnumMoniker it;rot.EnumRunning(out it);var m=new System.Runtime.InteropServices.ComTypes.IMoniker[1];while(it.Next(1,m,IntPtr.Zero)==0){string name;try{m[0].GetDisplayName(ctx,null,out name);}catch{continue;}if(name.EndsWith("SolidWorks_PID_"+pid,StringComparison.OrdinalIgnoreCase)){object o;rot.GetObject(m[0],out o);return (ISldWorks)o;}}throw new Exception("C研究会话ROT缺失");}
 static void Meter(string target){key=target;var r=File.ReadAllLines(book).Where(l=>l.Trim().Length>0).Select(l=>j.Deserialize<Dictionary<string,object>>(l)).ToArray();start=Convert.ToInt64(r[0]["tick"]);var q=r.Where(z=>z.ContainsKey("event")&&z["event"].ToString()=="reserve").ToArray();allpairs=q.Sum(z=>Convert.ToInt32(z["pair"]));n=q.Sum(z=>Convert.ToInt32(z["kernel"]));seq=q.Select(z=>Convert.ToInt32(z["id"])).DefaultIfEmpty(0).Max();var p=q.Where(z=>z["key"].ToString()==key).ToArray();cp=p.Sum(z=>Convert.ToInt32(z["kernel"]));npair=p.Sum(z=>Convert.ToInt32(z["pair"]));}

static T Data<T>(string n){return j.Deserialize<T>(File.ReadAllText(Path.Combine(wd,"D_input_"+n+".json")));} 
static void Dump(string fname,object data){SaveJson(Path.Combine(wd,fname+".json"),data);}
static void Old(int opid,string directory){
 pid=opid;sw=Connect();Need(sw.GetProcessID()==opid,"owned session");
 var docs=Arr(sw.GetDocuments()).Cast<IModelDoc2>().Select(x=>x.GetPathName()).ToArray();
 var permitted=Path.GetFullPath(directory)+Path.DirectorySeparatorChar;Need(docs.All(x=>!String.IsNullOrEmpty(x)&&Path.GetFullPath(x).StartsWith(permitted,StringComparison.OrdinalIgnoreCase)),"nonresearch documents in "+opid+": "+String.Join(";",docs.Where(x=>!x.StartsWith(permitted,StringComparison.OrdinalIgnoreCase))));
 if(docs.Length!=0)Need(K("close all owned research documents "+opid,()=>sw.CloseAllDocuments(true)),"closeAll "+opid);
 Need(sw.GetDocumentCount()==0,"prior study session uncleared");Write(D("event","owned_prior_closed","pid",opid,"paths",docs,"tick",Stopwatch.GetTimestamp()));
}
static bool Within(string f){return !String.IsNullOrWhiteSpace(f)&&Path.GetFullPath(f).StartsWith(Path.GetFullPath(nd)+Path.DirectorySeparatorChar,StringComparison.OrdinalIgnoreCase);}
static IModelDoc2 Open(string label){
 int e=0,w=0;var d=K("OpenDoc6."+label,()=>(IModelDoc2)sw.OpenDoc6(master,2,65,"",ref e,ref w));
 Write(D("event","opened","key",key,"case",label,"path",d==null?null:d.GetPathName(),"error",e,"warning",w,"tick",Stopwatch.GetTimestamp()));
 Need(d!=null&&e==0&&Within(d.GetPathName()),"open error "+e+" warn "+w);return d;
}
static Dictionary<string,object> Status(IModelDoc2 d,string label){
 var tops=Arr(K("top-level component status."+label,()=>((IAssemblyDoc)d).GetComponents(true))).Cast<IComponent2>().ToArray();
 var ac=tops.Where(t=>!t.IsSuppressed()).ToArray();
 Need(tops.Length==11&&ac.Length==1&&ac[0].Name2==Data<Dictionary<string,string>>("root")[key],"sole active parent "+key);
 var active=ac[0];Need(Within(active.GetPathName()),"external active subassembly "+active.GetPathName());
 var kids=Arr(K("113 resolved children."+label,()=>active.GetChildren())).Cast<IComponent2>().ToArray();
 Need(kids.Length==113,"children "+kids.Length);
 var map=Data<Dictionary<string,Dictionary<string,string>>>("names")[key].ToDictionary(x=>x.Value,x=>x.Key);
 var stat=kids.Select(t=>new {role=map[t.Name2.Split('/').Last()],name=t.Name2,path=t.GetPathName(),suppression=t.GetSuppression(),fixed_instance=t.IsFixed()}).ToArray();
 Need(stat.All(x=>Within(x.path)&&x.suppression==2&&x.fixed_instance),"unresolved or external child "+key+" "+String.Join(";",stat.Where(x=>!Within(x.path)||x.suppression!=2||!x.fixed_instance).Select(x=>x.path+":"+x.suppression)));
 var topo=tops.Select(t=>new{name=t.Name2,suppressed=t.IsSuppressed(),path=t.GetPathName(),reference_configuration=t.ReferencedConfiguration}).ToArray();
 var errors=new List<object>();int features=0; for(IFeature f=(IFeature)d.FirstFeature();f!=null;f=(IFeature)f.GetNextFeature()){features++;bool warn=false;int err=f.GetErrorCode2(out warn);if(err!=0||warn)errors.Add(D("feature",f.Name,"type",f.GetTypeName2(),"code",err,"warning",warn));}
 var status=D("key",key,"read",label,"active",d.ConfigurationManager.ActiveConfiguration.Name,"parent",active.Name2,"parent_path",active.GetPathName(),"top",topo,"instances",stat,"features",features,"feature_diagnostics",errors,"needs_rebuild",d.Extension.NeedsRebuild2);
 Dump("D_状态_"+key+"_"+label,status);
 Need(errors.Count==0,"feature diagnostics "+key+" "+label);
 return D("parent",active,"children",kids,"map",map);
}
static void VerifyPose(IModelDoc2 d){
 var info=Status(d,"reopen");var top=(IComponent2)info["parent"];var map=(Dictionary<string,string>)info["map"];
 var by=((IComponent2[])info["children"]).ToDictionary(t=>map[t.Name2.Split('/').Last()],t=>t);
 var tt=new Dictionary<string,double[]>();var raw=new Dictionary<string,object>();var selected=Data<string[]>("selected");
 foreach(string role in selected){var c=by[role];double[] t=(double[])K("independent transform "+role,()=>c.GetTotalTransform(false).ArrayData);tt[role]=t;raw[role]=D("T",t,"name",c.Name2,"path",c.GetPathName(),"suppression",c.GetSuppression(),"fixed",c.IsFixed());}
 Dump("D_逐实例实测_"+key,raw);
 var ext=new Dictionary<string,object>();var bc=new Dictionary<string,IBody2[]>();
 foreach(var side in new[]{"L.","R."})foreach(var role in new[]{"footplate","wheel","aux_wheel"}){
   var name=side+role;var c=by[name];var part=(IPartDoc)c.GetModelDoc2();IBody2[] bodies;
   if(!bc.TryGetValue(role,out bodies)){bodies=Arr(K("material bodies "+name,()=>part.GetBodies2(0,true))).Cast<IBody2>().ToArray();bc[role]=bodies;}Need(bodies.Length>0,"empty BREP");
   var a=tt[name];var vals=new List<object>();foreach(var body in bodies){double x=0,y=0,z=0;Need(K("extreme lower "+name,()=>body.GetExtremePoint(-a[2],-a[5],-a[8],out x,out y,out z)),"extrema");
   vals.Add(D("xyz_mm",Enumerable.Range(0,3).Select(i=>1000*(a[9+i]+x*a[i]+y*a[i+3]+z*a[i+6])).ToArray(),"part_m",new[]{x,y,z}));}ext[name]=vals;
 }
 Dump("D_足轮材料最低点_"+key,ext);
 if(key=="Q1_K012"){var faces=Arr(K("Q1 actual tire faces",()=>bc["wheel"][0].GetFaces()));var surf=K("Q1 actual tire cylinder",()=>(ISurface)((IFace2)faces[2]).GetSurface());var pp=(double[])surf.CylinderParams;Need(Math.Abs(pp[6]-.08350718781016766)<1e-9,"radius");
 var t=tt["L.wheel"];var a=Enumerable.Range(0,3).Select(i=>t[i]*pp[3]+t[i+3]*pp[4]+t[i+6]*pp[5]).ToArray();if(a[1]>0)a=a.Select(x=>-x).ToArray();Dump("D_Q1_胎环原生轴",D("axis",a,"heading_rad",Math.Atan2(a[0],-a[1]),"feature",2,"cylinder_local",pp));}
 var gaps=new List<object>();foreach(var v in Data<Dictionary<string,string[][]>>("pairs")[key]){
  object e=null,h=null;double distance=K("pair."+v[0]+"/"+v[1],()=>d.ClosestDistance(by[v[0]],by[v[1]],out e,out h),true);
  gaps.Add(D("slot",int.Parse(v[3]),"a",v[0],"b",v[1],"distance_mm",distance*1000,"prior_mm",Num(v[2]),"p_m",e,"q_m",h));
 }Dump("D_白名单_"+key,gaps);
}
static void Pose(){
 var d=(IModelDoc2)sw.GetOpenDocumentByName(master);if(d==null)d=Open("initial");
 if(d.ConfigurationManager.ActiveConfiguration.Name!=key)Need(K("switch "+key,()=>d.ShowConfiguration2(key)),"switch");
 var resolve=K("resolve lightweight components",()=>((IAssemblyDoc)d).ResolveAllLightWeightComponents(false));var rebuild=K("whole assembly rebuild",()=>d.ForceRebuild3(false));
 var prior=Status(d,"before_save");
 d.SetSaveFlag();int e=0,w=0;bool saved=K("save active "+key,()=>d.Save3(1,ref e,ref w));
 Write(D("event","rebuilt_saved","key",key,"resolve",resolve,"rebuild",rebuild,"error",e,"warning",w,"saved",saved,"tick",Stopwatch.GetTimestamp()));
 Need(saved&&e==0,"save "+e);Need(K("close and discard session model cache",()=>sw.CloseAllDocuments(true)),"close");Need(sw.GetDocumentCount()==0,"cached documents");
 d=Open("reopen");Need(d.ConfigurationManager.ActiveConfiguration.Name==key,"reopen active "+d.ConfigurationManager.ActiveConfiguration.Name+" expected "+key);VerifyPose(d);
}
public static void Execute(string dir,string step,string target){wd=dir;nd=Path.Combine(wd,"独立复开","Native");master=Path.Combine(nd,"Paraxis_O7P7_N16_W0_11配置.SLDASM");book=Path.Combine(wd,"D_流水.jsonl");Parent="D."+step+"."+target;Meter(target);
 try{
 if(step=="close_old"){var root=Directory.GetParent(wd).FullName;Old(43776,Path.Combine(root,"C_十配置"));Old(20176,Path.Combine(root,"B_共同E0"));Write(D("event","prior_sessions_cleared","tick",Stopwatch.GetTimestamp()));return;}
 if(step=="launch"){int id=K("launch independent SW process",()=>Process.Start(new ProcessStartInfo(@"E:\Apps\Solidwork\SOLIDWORKS\SLDWORKS.exe","/r"){WindowStyle=ProcessWindowStyle.Hidden}).Id);File.WriteAllText(Path.Combine(wd,"D_pid.txt"),id.ToString());return;}
 pid=int.Parse(File.ReadAllText(Path.Combine(wd,"D_pid.txt")));sw=Connect();Need(sw.GetProcessID()==pid,"PID mismatch");
 if(step=="empty"){int ct=sw.GetDocumentCount();Dump("D_新会话开机验收",D("pid",pid,"count",ct,"dir",nd));Need(ct==0,"new session already has docs");sw.SetCurrentWorkingDirectory(nd);return;}

 if(step=="diag"){
 var recs=File.ReadAllLines(book).Where(s=>s.Trim().Length>0).Select(s=>j.Deserialize<Dictionary<string,object>>(s)).Where(x=>x.ContainsKey("retry")&&Convert.ToInt32(x["retry"])>0).ToArray();
 Need(recs.Length<4&&!recs.Any(x=>x["key"].ToString()==key),"diagnostic retry limit");
 Write(D("event","reserve","id",++seq,"key",key,"parent","D.diag."+key,"op","additional native reopen/rebuild diagnostic","kernel",0,"retry",1,"pair",0,"tick",Stopwatch.GetTimestamp()));
 int e=0,w=0;var d=K("separate cold open named configuration",()=>(IModelDoc2)sw.OpenDoc6(master,2,65,key,ref e,ref w));Need(d!=null&&e==0&&d.ConfigurationManager.ActiveConfiguration.Name==key,"diag open");
 var log=new List<object>();Action<string> state=label=>{
 var docs=Arr(sw.GetDocuments()).Cast<IModelDoc2>().ToArray();var a=d.ConfigurationManager.ActiveConfiguration;log.Add(D("phase",label,"doc_ext_status",d.Extension.NeedsRebuild2,"config_needs_rebuild",a.NeedsRebuild,"save_mark",a.AddRebuildSaveMark,"dirty",a.IsDirty(),"save_flag",d.GetSaveFlag(),"active_doc",((IModelDoc2)sw.ActiveDoc).GetTitle(),"documents",docs.Select(x=>D("path",x.GetPathName(),"needs_rebuild",x.Extension.NeedsRebuild2,"save_flag",x.GetSaveFlag())).ToArray()));};
 state("just_opened");int err=0;K("activate current named config with native rebuild policy",()=>sw.ActivateDoc3(d.GetTitle(),false,2,ref err));state("after_activate");bool ok=K("explicit post-reopen full rebuild",()=>d.ForceRebuild3(false));state("post_explicit_rebuild");Need(ok&&d.Extension.NeedsRebuild2==0,"rebuild stays pending");Dump("D_复开原生状态诊断_"+key,D("key",key,"error",e,"warning",w,"activate_error",err,"rebuild_return",ok,"states",log));Need(K("close diagnostic without saving",()=>sw.CloseAllDocuments(true))&&sw.GetDocumentCount()==0,"close diagnostic");return;}
 if(step=="pose"){Pose();}else if(step=="seal"){
 var d=(IModelDoc2)sw.GetOpenDocumentByName(master);Need(d!=null&&d.ConfigurationManager.ActiveConfiguration.Name=="E0","E0 final state");
 var refs=Arr(K("resolve final master dependencies",()=>sw.GetDocumentDependencies2(master,true,false,false)));Dump("D_依赖最终读回",refs);
 Need(K("close independent project before publication",()=>sw.CloseAllDocuments(true))&&sw.GetDocumentCount()==0,"seal close");
 }else throw new Exception("action");Write(D("event","success","key",key,"action",step,"calls",n,"tick",Stopwatch.GetTimestamp()));
 }catch(Exception e){Write(D("event","stop","key",key,"action",step,"error",e.ToString(),"tick",Stopwatch.GetTimestamp()));throw;}
}
}