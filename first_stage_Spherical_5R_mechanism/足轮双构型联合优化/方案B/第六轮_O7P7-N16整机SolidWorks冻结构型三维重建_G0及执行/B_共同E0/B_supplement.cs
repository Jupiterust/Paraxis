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
 static void Run(){
 sw=Connect();Need(sw.GetProcessID()==20176,"独立进程号不符");mu=(IMathUtility)sw.GetMathUtility();mod=(IModeler)sw.GetModeler();
 string outfile=Path.Combine(wd,"Native","Paraxis_O7P7_N16_W0.SLDASM");var d=(IModelDoc2)sw.GetOpenDocumentByName(outfile);Need(d!=null,"E0未打开");
 int er=0;K("supplement.activate",()=>sw.ActivateDoc3(d.GetTitle(),false,1,ref er));var a=(IAssemblyDoc)d;var allComps=Arr(K("readback component list",()=>a.GetComponents(false))).Cast<IComponent2>().ToDictionary(c=>c.Name2);
 var source=ser.Deserialize<Dictionary<string,Dictionary<string,object>>>(File.ReadAllText(Path.Combine(wd,"B_实例原生读回.json")));var by=source.ToDictionary(p=>p.Key,p=>allComps[p.Value["component"].ToString()]);
 var mesh=Path.Combine(wd,"B_原生显示网格");Directory.CreateDirectory(mesh);var table=new Dictionary<string,object>();var uniq=new Dictionary<string,object>();
 foreach(var e in by){var c=e.Value;string path=c.GetPathName();string id=Path.GetFileNameWithoutExtension(path);var mdl=(IModelDoc2)c.GetModelDoc2();var part=(IPartDoc)mdl;
 if(!uniq.ContainsKey(id)){var flat=(float[])K("native mesh "+id,()=>part.GetTessTriangles(true));Need(flat!=null&&flat.Length>0&&flat.Length%9==0,"invalid mesh "+id);byte[] bytes=new byte[flat.Length*4];Buffer.BlockCopy(flat,0,bytes,0,bytes.Length);File.WriteAllBytes(Path.Combine(mesh,id+".f32"),bytes);
 var mass=K("mass "+id,()=> (IMassProperty)mdl.Extension.CreateMassProperty());mass.UseSystemUnits=true;string db="";var mat=part.GetMaterialPropertyName2(mdl.ConfigurationManager.ActiveConfiguration.Name,out db);
 uniq[id]=new{triangles=flat.Length/9,mass_kg=mass.Mass,density=mass.Density,material=mat,database=db,overridden=mass.OverrideMass};}
 table[e.Key]=new{part=id,transform=(double[])c.Transform2.ArrayData,isFixed=c.IsFixed(),swName=c.Name2};}
 File.WriteAllText(Path.Combine(wd,"B_原生显示索引及CAD质量.json"),ser.Serialize(new{components=table,parts=uniq}));
 var gaps=new List<object>();foreach(var side in new[]{"L.","R."}){string[,] slots={{"clamp1","CPE"},{"clamp2","CPE"},{"bridge","CPE"},{"N1_case","N2_case"},{"N1_rod","wheel"},{"N2_rod","wheel"},{"N1_rod","hub"},{"N2_rod","hub"},{"N1_rod","carrier"},{"N2_rod","carrier"},{"N1_rod","aux_wheel"},{"N2_rod","aux_wheel"},{"N1_rod","footplate"},{"N2_rod","footplate"},{"N1_Upin","bridge_cross"},{"N2_Upin","bridge_cross"},{"N1_Veye","missing_ear1"},{"N2_Veye","missing_ear2"}};
 for(int i=0;i<slots.GetLength(0);i++){string ka=side+slots[i,0],kb=side+slots[i,1];if(!by.ContainsKey(kb)||i==1){gaps.Add(new{side=side,slot=i+1,a=ka,b=kb,status=i==1?"分叉面须另作局部特征核验":"当前注册集无对应独立实体"});continue;}
 object p=null,q=null;double dis=K(ka+" / "+kb,()=>d.ClosestDistance(by[ka],by[kb],out p,out q),true);gaps.Add(new{side=side,slot=i+1,a=ka,b=kb,distance_mm=dis*1000,p_m=p,q_m=q,status=dis<0?"无可靠读数":dis>0?"E0研究实体分离":"零距离；交体与设计接触须分辨"});}}
 File.WriteAllText(Path.Combine(wd,"B_定姿白名单件对.json"),ser.Serialize(gaps));
 var upperFaces=new Dictionary<string,object>();foreach(var k in new[]{"L.L1","L.L4","L.G2_L1","L.G2_L4","R.L1","R.L4","R.G2_L1","R.G2_L4","L.aux_wheel","R.aux_wheel"}){var c=by[k];upperFaces[k]=WorldFaces(k,c,(double[])c.Transform2.ArrayData);}File.WriteAllText(Path.Combine(wd,"B_主动连杆和辅助轮面读回.json"),ser.Serialize(upperFaces));}
 public static string MainRun(string dir){wd=dir;parts=Path.Combine(wd,"Native","Parts");ledger=Path.Combine(wd,"B_流水.jsonl");var lines=File.ReadAllLines(ledger);var first=ser.Deserialize<Dictionary<string,object>>(lines[0]);start=Convert.ToInt64(first["tick"]);calls=lines.Count(l=>l.Contains("\"reserve\""));ser.MaxJsonLength=Int32.MaxValue;
 try{Run();return "native geometry completed";}catch(Exception ex){Log(new{ev="pause",error=ex.ToString(),tick=Stopwatch.GetTimestamp(),kernel=calls,pairs=pairs});throw;}
 }
}