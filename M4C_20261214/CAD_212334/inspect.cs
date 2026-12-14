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
public static void Go(string path){
 ledger=Path.Combine(path,"inspect.jsonl");Check(!File.Exists(ledger),"no replay");
 ISldWorks sw=Owned();
 try{
 Check(sw.GetDocumentCount()==0,"blank");sw.CommandInProgress=true;
 int e=0,w=0;
 var d=(IModelDoc2)sw.OpenDoc6(Path.Combine(path,"C12R_Neutral.SLDASM"),2,3,"",ref e,ref w);
 Log("open",new{e,w});Check(e==0&&d!=null,"open");
 d.ForceRebuild3(false);var a=(IAssemblyDoc)d;
 Log("status",new{rebuild=d.Extension.NeedsRebuild2,readonlyMode=d.IsOpenedReadOnly()});
 var parts=((object[])a.GetComponents(true)).Cast<IComponent2>().GroupBy(c=>c.GetPathName());
 foreach(var group in parts){
 var c=group.First(); Check(c.GetPathName().StartsWith(path,StringComparison.OrdinalIgnoreCase),"path");
 IModelDoc2 m=(IModelDoc2)c.GetModelDoc2();
 var mp=(IMassProperty)m.Extension.CreateMassProperty();mp.UseSystemUnits=true;
 var tri=(float[])((IPartDoc)m).GetTessTriangles(true);
 string id=Path.GetFileNameWithoutExtension(c.GetPathName());
 Log("item",new{id,n=group.Count(),overridden=mp.UserAssigned,g=mp.Mass*1000,mm3=mp.Volume*1e9,faces=tri.Length/9});
 File.WriteAllText(Path.Combine(path,id+".mesh.json"),json.Serialize(tri.Select(x=>Math.Round(x*1000,5)).ToArray()));
 }
 Log("done",true);
 }catch(Exception ex){Log("error",ex.ToString());throw;}
 finally{sw.CommandInProgress=false;
 var docs=sw.GetDocuments() as object[];
 if(docs==null||docs.Cast<IModelDoc2>().All(x=>x.GetPathName().StartsWith(path,StringComparison.OrdinalIgnoreCase))){sw.CloseAllDocuments(true);sw.ExitApp();Log("exit",true);}}
 }
}
