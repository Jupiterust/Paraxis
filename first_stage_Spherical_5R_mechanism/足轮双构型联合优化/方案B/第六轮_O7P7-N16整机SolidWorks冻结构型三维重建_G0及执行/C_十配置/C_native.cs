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
public static class CNative {
 static ISldWorks sw;static string wd,nd,book,key,master;
 static JavaScriptSerializer j=new JavaScriptSerializer{MaxJsonLength=int.MaxValue,RecursionLimit=200};
 static long start;static int seq,n,cp,npair;static int pid;
 static string[] KeyList={"I_L_064","I_R_064","I_L_080","I_R_080","II_L_064","II_L_080","II_R_064","II_R_080","Wheel_450","Q1_K012"};
 static string Parent;
 static Dictionary<string,object> D(params object[] v){var d=new Dictionary<string,object>();for(int i=0;i<v.Length;i+=2)d.Add((string)v[i],v[i+1]);return d;}
 static void Need(bool ok,string s){if(!ok)throw new InvalidOperationException(s);}
 static void SaveJson(string path,object v){var text=j.Serialize(v);string tmp=path+".tmp";File.WriteAllText(tmp,text,new UTF8Encoding(false));if(File.Exists(path))File.Replace(tmp,path,null);else File.Move(tmp,path);}
 static void Write(object r){var b=new UTF8Encoding(false).GetBytes(j.Serialize(r)+"\n");using(var f=new FileStream(book,FileMode.Append,FileAccess.Write,FileShare.Read)){f.Write(b,0,b.Length);f.Flush(true);}}
 static int Reserve(string name,bool pair){long now=Stopwatch.GetTimestamp();if((now-start)/(double)Stopwatch.Frequency>=36000||n>=3000||cp>=300||(pair&&npair>=80))throw new InvalidOperationException("budget stop before "+name);int id=++seq;Write(D("event","reserve","id",id,"key",key,"parent",Parent,"op",name,"kernel",1,"pair",pair?1:0,"retry",0,"tick",now));n++;cp++;if(pair)npair++;return id;}
 static T K<T>(string s,Func<T> f,bool pair=false){int id=Reserve(s,pair);try{var v=f();Write(D("event","end","id",id,"key",key,"tick",Stopwatch.GetTimestamp()));return v;}catch(Exception e){Write(D("event","exception","id",id,"key",key,"tick",Stopwatch.GetTimestamp(),"error",e.Message));throw;}}
 static object[] Arr(object o){return o is Array?((Array)o).Cast<object>().ToArray():new object[0];}
 static double Num(string s){return double.Parse(s,CultureInfo.InvariantCulture);}
 static double[] I(){return new[]{1.0,0,0,0,1,0,0,0,1,0,0,0,1,0,0,0};}
 [DllImport("ole32.dll")]static extern int GetRunningObjectTable(uint r,out System.Runtime.InteropServices.ComTypes.IRunningObjectTable rot);
 [DllImport("ole32.dll")]static extern int CreateBindCtx(uint r,out System.Runtime.InteropServices.ComTypes.IBindCtx ctx);
 static ISldWorks Connect(){System.Runtime.InteropServices.ComTypes.IRunningObjectTable rot;System.Runtime.InteropServices.ComTypes.IBindCtx ctx;GetRunningObjectTable(0,out rot);CreateBindCtx(0,out ctx);System.Runtime.InteropServices.ComTypes.IEnumMoniker it;rot.EnumRunning(out it);var m=new System.Runtime.InteropServices.ComTypes.IMoniker[1];while(it.Next(1,m,IntPtr.Zero)==0){string name;try{m[0].GetDisplayName(ctx,null,out name);}catch{continue;}if(name.EndsWith("SolidWorks_PID_"+pid,StringComparison.OrdinalIgnoreCase)){object o;rot.GetObject(m[0],out o);return (ISldWorks)o;}}throw new Exception("C研究会话ROT缺失");}
 static void Meter(string target){key=target;var r=File.ReadAllLines(book).Where(l=>l.Trim().Length>0).Select(l=>j.Deserialize<Dictionary<string,object>>(l)).ToArray();start=Convert.ToInt64(r[0]["tick"]);var q=r.Where(z=>z.ContainsKey("event")&&z["event"].ToString()=="reserve").ToArray();n=q.Sum(z=>Convert.ToInt32(z["kernel"]));seq=q.Select(z=>Convert.ToInt32(z["id"])).DefaultIfEmpty(0).Max();var p=q.Where(z=>z["key"].ToString()==key).ToArray();cp=p.Sum(z=>Convert.ToInt32(z["kernel"]));npair=p.Sum(z=>Convert.ToInt32(z["pair"]));}
 static IModelDoc2 NewAsm(){var m=K("New.Assembly",()=> (IModelDoc2)sw.NewDocument(@"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\Assembly.ASMDOT",0,0,0));Need(m!=null,"装配模板");return m;}
 static IModelDoc2 OpenAsm(string f){var m=(IModelDoc2)sw.GetOpenDocumentByName(f);if(m==null){int e=0,w=0;m=K("open."+Path.GetFileName(f),()=>(IModelDoc2)sw.OpenDoc6(f,2,65,"",ref e,ref w));Need(m!=null,"open "+e);}return m;}
 static void Save(IModelDoc2 d,string path){int e=0,w=0;bool ok=K("save."+Path.GetFileName(path),()=>d.Extension.SaveAs(path,0,1,null,ref e,ref w));Need(ok&&e==0,"save "+e);}
 static void Activate(IModelDoc2 d){int e=0;K("activate."+d.GetTitle(),()=>sw.ActivateDoc3(d.GetTitle(),false,1,ref e));}
 static IComponent2 Insert(IAssemblyDoc a,string f,double[] t,string role){var ar=Arr(K("insert."+role,()=>a.AddComponents3(new[]{f},t,new[]{""})));Need(ar.Length==1,"insert "+role+" length "+ar.Length);return (IComponent2)ar[0];}
 static void Fix(IModelDoc2 d,List<IComponent2> cs){var un=cs.Where(c=>!c.IsFixed()).ToArray();if(un.Length==0)return;d.ClearSelection2(true);
 foreach(var c in un)Need(c.Select4(true,null,false),"fix selection "+c.Name2);K("fix selected set."+un.Length,()=>{((IAssemblyDoc)d).FixComponent();return 1;});d.ClearSelection2(true);Need(cs.All(c=>c.IsFixed()),"unfixed parent");}
 static void Rebuild(IModelDoc2 d){K("force rebuild",()=>d.ForceRebuild3(false));}
 static void Init(){
 Need(!File.Exists(master),"exists");var d=NewAsm();var c0=d.ConfigurationManager.ActiveConfiguration;c0.Name="E0";c0.SuppressNewComponentModels=true;
 string e0=Path.Combine(nd,"Paraxis_O7P7_N16_W0.SLDASM");var c=Insert((IAssemblyDoc)d,e0,I(),"E0");Fix(d,new List<IComponent2>{c});Save(d,master);SaveJson(Path.Combine(wd,"C_根配置组件.json"),new Dictionary<string,string>{{"E0",c.Name2}});}
 static Dictionary<string,string> Roles(){return j.Deserialize<Dictionary<string,string>>(File.ReadAllText(Path.Combine(wd,"C_零件键.json")));}
 static void Build(string cfg){var mats=File.ReadAllLines(Path.Combine(wd,"C_构造位姿.tsv")).Where(l=>l.StartsWith(cfg+"\t",StringComparison.Ordinal)).Select(l=>l.Split('\t')).ToArray();var roles=Roles();Need(mats.Length==113 && mats.Select(l=>l[1]).Distinct().Count()==113 &&mats.All(l=>l.Length==18&&roles.ContainsKey(l[1])),"pose rows "+cfg);
 var f=Path.Combine(nd,"Pose_"+cfg+".SLDASM");Need(!File.Exists(f),"partial pose exists; audited resume required");
 var d=NewAsm();d.ConfigurationManager.ActiveConfiguration.Name=cfg;
 var modelView=(IModelView)d.ActiveView;modelView.EnableGraphicsUpdate=false;var ar=new List<IComponent2>();var names=new Dictionary<string,string>();
 try{foreach(var l in mats){string role=l[1];var c=Insert((IAssemblyDoc)d,Path.Combine(nd,"Parts",roles[role]),l.Skip(2).Select(Num).ToArray(),role);ar.Add(c);names[role]=c.Name2;
 if(ar.Count==50||ar.Count==90){Save(d,f);SaveJson(Path.Combine(wd,"C_在制_"+cfg+".json"),names);}}
 Fix(d,ar);Rebuild(d);Save(d,f);SaveJson(Path.Combine(wd,"C_实例名_"+cfg+".json"),names);
 }finally{modelView.EnableGraphicsUpdate=true;}
 sw.CloseDoc(d.GetTitle());
 }
 static Dictionary<string,string> RootTable(){return j.Deserialize<Dictionary<string,string>>(File.ReadAllText(Path.Combine(wd,"C_根配置组件.json")));}
 static IComponent2[] Top(IModelDoc2 d){return Arr(K("top-level components",()=>((IAssemblyDoc)d).GetComponents(true))).Cast<IComponent2>().ToArray();}
 static void AddRoot(string cfg){var f=Path.Combine(nd,"Pose_"+cfg+".SLDASM");if(!File.Exists(f))throw new Exception("missing pose");var d=OpenAsm(master);Activate(d);var a=(IAssemblyDoc)d;
 if(d.ConfigurationManager.ActiveConfiguration.Name!="E0")Need(K("return E0",()=>d.ShowConfiguration2("E0")),"original E0 switch");
 var eo=Top(d).First(z=>z.Name2==RootTable()["E0"]);if(eo.IsSuppressed()){Need(K("restore original E0 visibility",()=>eo.SetSuppression2(2))==2,"resolve E0");}
 var ca=K("add configuration."+cfg,()=> (IConfiguration)d.AddConfiguration3(cfg,"archive pose "+cfg,"",4));Need(ca!=null,"add config");if(d.ConfigurationManager.ActiveConfiguration.Name!=cfg)Need(K("activate."+cfg,()=>d.ShowConfiguration2(cfg)),"activate "+cfg);ca.SuppressNewComponentModels=false;
 var tbl=RootTable();var previous=Top(d).Where(c=>!c.IsSuppressed()).ToArray();foreach(var c in previous){int st=K("suppress previous."+c.Name2,()=>c.SetSuppression2(0));Need(st==2 && c.IsSuppressed(),"suppress state "+st);}
 var n=Insert(a,f,I(),cfg);n.ReferencedConfiguration=cfg;if(n.IsSuppressed()){int rr=K("resolve inserted pose",()=>n.SetSuppression2(2));Need(rr==2&&!n.IsSuppressed(),"resolve inserted "+rr);}ca.SuppressNewComponentModels=true;Fix(d,new List<IComponent2>{n});Rebuild(d);Save(d,master);tbl[cfg]=n.Name2;SaveJson(Path.Combine(wd,"C_根配置组件.json"),tbl);
 var active=Top(d).Where(c=>!c.IsSuppressed()).ToArray();Need(active.Length==1&&active[0].Name2==n.Name2,"unexpected active root");
 }
 static void Readback(string cfg){
 var d=OpenAsm(master);Activate(d);if(d.ConfigurationManager.ActiveConfiguration.Name!=cfg)Need(K("switch."+cfg,()=>d.ShowConfiguration2(cfg)),"switch");
 var tops=Top(d).Where(c=>!c.IsSuppressed()).ToArray();Need(tops.Length==1,"active pose count "+tops.Length);var p=tops[0];Need(p.Name2==RootTable()[cfg],"wrong active pose");double[] pt=(double[])K("root transform",()=>p.GetTotalTransform(false).ArrayData);Need(pt.Zip(I(),(x,y)=>Math.Abs(x-y)).Max()<1e-9,"root transform");
 var children=Arr(K("resolve children",()=>p.GetChildren())).Cast<IComponent2>().ToDictionary(c=>c.Name2.Split('/').Last());
 var names=j.Deserialize<Dictionary<string,string>>(File.ReadAllText(Path.Combine(wd,"C_实例名_"+cfg+".json")));
 Need(children.Count==113,"observed children "+children.Count);var by=new Dictionary<string,IComponent2>();var raw=new Dictionary<string,object>();var tv=new Dictionary<string,double[]>();
 foreach(var row in names){var c=children[row.Value];double[] t=(double[])K("read native full transform."+row.Key,()=>c.GetTotalTransform(false).ArrayData);
 Need(!c.IsSuppressed(),"unexpected suppressed "+row.Key);by[row.Key]=c;tv[row.Key]=t;raw[row.Key]=D("T",t,"path",c.GetPathName(),"name",c.Name2,"suppression",c.GetSuppression(),"fixed",c.IsFixed());}
 SaveJson(Path.Combine(wd,"C_逐实例实测_"+cfg+".json"),raw);
 var ext=new Dictionary<string,object>();var bc=new Dictionary<string,IBody2[]>();
 foreach(var side in new[]{"L.","R."})foreach(var r in new[]{"footplate","wheel","aux_wheel"}){string k=side+r;var c=by[k];var part=(IPartDoc)c.GetModelDoc2();
 IBody2[] bodies;if(!bc.TryGetValue(r,out bodies)){bodies=Arr(K("native bodies."+k,()=>part.GetBodies2(0,true))).Cast<IBody2>().ToArray();bc[r]=bodies;}Need(bodies.Length>0,"no material geometry "+k);
 var a=tv[k];var vals=new List<object>();foreach(var b in bodies){double x=0,y=0,z=0; bool ok=K("lowest native point."+k,()=>b.GetExtremePoint(-a[2],-a[5],-a[8],out x,out y,out z));Need(ok,"extreme");
 var xyz=Enumerable.Range(0,3).Select(i=>1000*(a[9+i]+x*a[i]+y*a[3+i]+z*a[6+i])).ToArray();vals.Add(D("xyz_mm",xyz,"part_m",new[]{x,y,z}));}ext[k]=vals;}
 SaveJson(Path.Combine(wd,"C_足轮材料最低点_"+cfg+".json"),ext);
 if(cfg=="Q1_K012"){var ff=Arr(K("Q1 live main tire body face list",()=>bc["wheel"][0].GetFaces()));var surf=K("Q1 live main tire outer analytic cylinder",()=>(ISurface)((IFace2)ff[2]).GetSurface());var cyl=(double[])surf.CylinderParams;Need(cyl!=null&&Math.Abs(cyl[6]*1000-83.50718781016766)<1e-6,"Q1 main tire true radius");var mt=tv["L.wheel"];var axis=Enumerable.Range(0,3).Select(i=>mt[i]*cyl[3]+mt[3+i]*cyl[4]+mt[6+i]*cyl[5]).ToArray();if(axis[1]>0)axis=axis.Select(x=>-x).ToArray();var yaw=Math.Atan2(axis[0],-axis[1]);SaveJson(Path.Combine(wd,"C_Q1_当前配置胎环解析轴.json"),D("world_axis",axis,"heading_rad",yaw,"radius_mm",cyl[6]*1000,"local_cylinder",cyl,"part",by["L.wheel"].GetPathName(),"face_index",2));}

 var gaps=new List<object>();
 foreach(var s in new[]{"L.","R."}){string[,] slots={{"clamp1","CPE"},{"clamp2","CPE_other"},{"bridge","CPE"},{"N1_case","N2_case"},{"N1_rod","wheel"},{"N2_rod","wheel"},{"N1_rod","hub"},{"N2_rod","hub"},{"N1_rod","carrier"},{"N2_rod","carrier"},{"N1_rod","aux_wheel"},{"N2_rod","aux_wheel"},{"N1_rod","footplate"},{"N2_rod","footplate"},{"N1_Upin","bridge_cross"},{"N2_Upin","bridge_cross"},{"N1_Veye","ear1"},{"N2_Veye","ear2"}};
 for(int i=0;i<slots.GetLength(0);i++){string ka=s+slots[i,0],kb=s+slots[i,1];if(!by.ContainsKey(kb)){gaps.Add(D("slot",i+1,"a",ka,"b",kb,"status","foot bracket missing"));continue;}
 object e=null,h=null;double dis=K("pair."+ka+"/"+kb,()=>d.ClosestDistance(by[ka],by[kb],out e,out h),true);
 gaps.Add(D("slot",i+1,"a",ka,"b",kb,"distance_mm",dis*1000,"p_m",e,"q_m",h,"category",i==0?"design contact":dis<0?"unresolved":dis<1e-9?"zero/overlap unresolved":"separated research solids"));}
 }
 SaveJson(Path.Combine(wd,"C_白名单_"+cfg+".json"),gaps);
 }
 static void CheckRoot(string cfg){var d=OpenAsm(master);if(d.ConfigurationManager.ActiveConfiguration.Name!=cfg)Need(K("final switch "+cfg,()=>d.ShowConfiguration2(cfg)),"final switch");
 var active=Top(d).Where(c=>!c.IsSuppressed()).ToArray();Need(active.Length==1&&active[0].Name2==RootTable()[cfg],"final cross-config suppression failure "+cfg);var list=Arr(K("final child count",()=>active[0].GetChildren()));Need(list.Length==113,"final child count "+list.Length);Write(D("event","configuration_verified","key",cfg,"name",active[0].Name2,"children",list.Length,"tick",Stopwatch.GetTimestamp()));}
 public static string Execute(string directory,string action,string target){wd=directory;nd=Path.Combine(wd,"Native");book=Path.Combine(wd,"C_流水.jsonl");master=Path.Combine(nd,"Paraxis_O7P7_N16_W0_11配置.SLDASM");
 pid=int.Parse(File.ReadAllText(Path.Combine(wd,"C_currentPID.txt")));Need(KeyList.Contains(target),"unknown archive");Meter(target);Parent=target+"."+action;Write(D("event","enter","key",target,"action",action,"tick",Stopwatch.GetTimestamp()));
 try{sw=Connect();Need(sw.GetProcessID()==pid,"session isolation");if(action=="repair"){var d=OpenAsm(master);Need(d.ConfigurationManager.ActiveConfiguration.Name==target,"active changed");var p=Top(d).First(c=>c.Name2==RootTable()[target]);Need(p.IsSuppressed(),"unexpected repair state");d.ConfigurationManager.ActiveConfiguration.SuppressNewComponentModels=false;Need(K("resolve target pose",()=>p.SetSuppression2(2))==2&&!p.IsSuppressed(),"resolve failed");d.ConfigurationManager.ActiveConfiguration.SuppressNewComponentModels=true;Rebuild(d);Save(d,master);Readback(target);}else if(action=="inspect"){var d=OpenAsm(master);var tt=Top(d);SaveJson(Path.Combine(wd,"C_配置状态_"+target+".json"),D("active",d.ConfigurationManager.ActiveConfiguration.Name,"outer",tt.Select(c=>D("name",c.Name2,"supp",c.GetSuppression(),"suppFlag",c.IsSuppressed(),"refCfg",c.ReferencedConfiguration)).ToArray(),"saved",RootTable()));}else if(action=="init")Init();else if(action=="build"){Build(target);AddRoot(target);Readback(target);}else if(action=="register"){AddRoot(target);Readback(target);}else if(action=="readback"){Readback(target);}else if(action=="final"){CheckRoot(target);}else if(action=="finish"){CheckRoot("E0");var d=OpenAsm(master);Save(d,master);var refs=Arr(K("master resolved dependencies",()=>sw.GetDocumentDependencies2(master,true,false,false)));SaveJson(Path.Combine(wd,"C_主装配原生引用.json"),refs);var cfgs=Arr(d.GetConfigurationNames());SaveJson(Path.Combine(wd,"C_主装配配置名.json"),cfgs);}else throw new Exception("action");
 Write(D("event","exit","key",target,"action",action,"tick",Stopwatch.GetTimestamp(),"kernel",cp,"pairs",npair));return target+" "+action+" "+cp+" / 300";
 }catch(Exception ex){Write(D("event","interrupt","key",target,"action",action,"tick",Stopwatch.GetTimestamp(),"kernel",cp,"error",ex.ToString()));throw;}
 }
}