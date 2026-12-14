using System;
using System.IO;
using System.Diagnostics;
using System.Linq;
using System.Runtime.InteropServices;
using System.Runtime.InteropServices.ComTypes;
using System.Web.Script.Serialization;
using SolidWorks.Interop.sldworks;
using SolidWorks.Interop.swconst;
public static class ParaxisRead {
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
 public static void Go(string n,string[] keys,string[] parents,string wd){
 string dir=Path.Combine(wd,"SW_"+DateTime.Now.ToString("HHmmss"));
 Check(!Directory.Exists(dir),"duplicate"); Directory.CreateDirectory(dir);
 ledger=Path.Combine(dir,"events.jsonl");
 string path=Directory.GetFiles(n,"Paraxis_O7P7_N16_W0_11*.SLDASM").Single();
 Check(n.StartsWith(@"E:\Paraxis\",StringComparison.OrdinalIgnoreCase)&&keys.Length==11&&keys[0]=="E0","path");
 var before=Process.GetProcessesByName("SLDWORKS").Select(q=>q.Id).ToArray();
 Log("session",new{path,before});
 ISldWorks app=Owned();
 int pid=app.GetProcessID();
 Log("identity",new{pid,docs=app.GetDocumentCount()});
 Check(!before.Contains(pid)&&app.GetDocumentCount()==0,"refuse existing session");
 try {
 int e=0,w=0;
 Log("open",path);
 IModelDoc2 d=(IModelDoc2)app.OpenDoc6(path,2,67,"E0",ref e,ref w);
 Log("opened",new{e,w});
 Check(d!=null&&e==0&&Same(d.GetPathName(),path)&&d.IsOpenedReadOnly(),"read-only identity");
 for(int i=0;i<11;i++){
 string key=keys[i];
 if(i>0){Log("select",key);Check(d.ShowConfiguration2(key),"switch "+key);}
 Check(d.ConfigurationManager.ActiveConfiguration.Name==key && Same(d.GetPathName(),path),"config "+key);
 Log("members",key);
 var all=((object[])((IAssemblyDoc)d).GetComponents(true)).Cast<IComponent2>().ToArray();
 var top=all.Single(c=>!c.IsSuppressed());
 Check(all.Length==11&&Same(top.GetPathName(),Path.Combine(n,parents[i]))&&top.ReferencedConfiguration==key,"top "+top.GetPathName());
 var kids=((object[])top.GetChildren()).Cast<IComponent2>().ToArray();
 var ids=kids.Select(c=>new {name=c.Name2,file=c.GetPathName(),supp=c.GetSuppression(),cfg=c.ReferencedConfiguration}).ToArray();
 Check(kids.Length==113&&ids.All(v=>v.supp==2&&Same(Path.GetDirectoryName(v.file),Path.Combine(n,"Parts"))),"child identity");
 Log("mass",key);
 IMassProperty mp=(IMassProperty)d.Extension.CreateMassProperty();
 mp.UseSystemUnits=true;
 var rec=new {key,path,parent=top.GetPathName(),pid,children=ids,kg=mp.Mass,m3=mp.Volume,com_m=mp.CenterOfMass,I_kgm2=mp.GetMomentOfInertia((int)swMassPropertyMoment_e.swMassPropertyMomentAboutCenterOfMass),principal=mp.PrincipleMomentsOfInertia,overridden=mp.UserAssigned,readonlyDoc=d.IsOpenedReadOnly(),rebuild=d.Extension.NeedsRebuild2};
 File.WriteAllText(Path.Combine(dir,key+".json"),json.Serialize(rec));
 Log("return",new{key,rec.kg,rec.com_m});
 Check(Math.Abs(rec.kg-5.999077511619306)<1e-6 && rec.readonlyDoc,"mass scope");
 }
 }catch(Exception ex){Log("stop",ex.ToString());throw;}
 finally{
 var docs=app.GetDocuments() as object[];
 if(docs==null||docs.Cast<IModelDoc2>().All(v=>v.GetPathName().StartsWith(n+"\\",StringComparison.OrdinalIgnoreCase))){
 Log("exit_owned",pid);app.ExitApp();
 }else Log("leave_open","other documents");
 }
 Console.WriteLine(dir);
 }
}
