using System;
using System.Linq;
using System.IO;
using System.Collections.Generic;
using System.Globalization;
using System.Runtime.InteropServices;
using SolidWorks.Interop.sldworks;
using SolidWorks.Interop.swconst;
public static class C3 {
 static ISldWorks sw;
 static IMathUtility Math {get{return (IMathUtility)sw.GetMathUtility();}}
 static IModeler Mod {get{return (IModeler)sw.GetModeler();}}
 static object[] Arr(object a){return a is Array?((Array)a).Cast<object>().ToArray():new object[0];}
 static Dictionary<string,object> D(params object[] a){var y=new Dictionary<string,object>();for(int i=0;i<a.Length;i+=2)y.Add((string)a[i],a[i+1]);return y;}
 static void Need(bool ok,string msg){if(!ok)throw new Exception(msg);}
 static double[] V(double[] a,int n=0){return a.Skip(n).Take(3).ToArray();}
 static double[] Sc(double[] a,double k){return a.Select(v=>v*k).ToArray();}
 static double[] XYZ(int k,double x){var a=new double[3];a[k]=x;return a;}
 static double Num(string s){return double.Parse(s,CultureInfo.InvariantCulture);}
 static MathTransform TF(double[] a){return (MathTransform)Math.CreateTransform(a);}
 static double[] At(IComponent2 c){return (double[])c.Transform2.ArrayData;}
 static bool own;
 static IModelDoc2 Open(string path, bool ro){
   var e=0;var w=0;
   var d=(IModelDoc2)sw.GetOpenDocumentByName(path);
   own=d==null;
   if(own)d=(IModelDoc2)sw.OpenDoc6(path,Path.GetExtension(path).ToUpperInvariant()==".SLDASM"?2:1,ro?3:1,"",ref e,ref w);
   Need(d!=null,"Open "+path+" error "+e);return d;
 }
 static void Save(IModelDoc2 d,string p){int e=0,w=0;Need(d.Extension.SaveAs(p,0,1,null,ref e,ref w)&&e==0,"Save "+p+" "+e);}
 static IComponent2[] Comps(IModelDoc2 d){return Arr(((IAssemblyDoc)d).GetComponents(false)).Cast<IComponent2>().ToArray();}
 static void Fix(IModelDoc2 d,IComponent2 c,bool fix){
    if(c.IsFixed()==fix)return;d.ClearSelection2(true);
    Need(c.Select4(false,null,false),"Select "+c.Name2);
    if(fix)((IAssemblyDoc)d).FixComponent();else ((IAssemblyDoc)d).UnfixComponent();
 }
 static IBody2[] PartBodies(IModelDoc2 d){return Arr(((IPartDoc)d).GetBodies2(0,true)).Cast<IBody2>().ToArray();}
 static IBody2 Body(IComponent2 c){
  var a=PartBodies((IModelDoc2)c.GetModelDoc2());Need(a.Length==1,"Single solid "+c.Name2);return a[0];
 }
 static IBody2 SolidAt(IComponent2 c){
  var b=(IBody2)Body(c).Copy();Need(b.ApplyTransform(c.Transform2),"Transform "+c.Name2);return b;
 }
 static double[] Bounds(IBody2 b){
  var p=new double[6];for(int k=0;k<3;k++){var n=XYZ(k,1);double x,y,z;
  Need(b.GetExtremePoint(n[0],n[1],n[2],out x,out y,out z),"Maximum");p[k+3]=new[]{x,y,z}[k];
  Need(b.GetExtremePoint(-n[0],-n[1],-n[2],out x,out y,out z),"Minimum");p[k]=new[]{x,y,z}[k];}
  return Sc(p,1000);
 }
 static Dictionary<string,object> partPropsCache=new Dictionary<string,object>();
 static object Properties(IModelDoc2 d) {
  var propKey=d.GetPathName(); if(d is IPartDoc&&partPropsCache.ContainsKey(propKey))return partPropsCache[propKey];
  var m=(IMassProperty)d.Extension.CreateMassProperty();m.UseSystemUnits=true;
  var mat="";var db="";
  if(d is IPartDoc)mat=((IPartDoc)d).GetMaterialPropertyName2(d.ConfigurationManager.ActiveConfiguration.Name,out db);
  var result=D("mass_kg",m.Mass,"density_kg_m3",m.Density,"volume_m3",m.Volume,"CoM_mm",Sc((double[])m.CenterOfMass,1000),
   "inertia_SW_api_kg_m2",m.GetMomentOfInertia(0),"configuration",d.ConfigurationManager.ActiveConfiguration.Name,"material",mat,
   "overrides",new[]{m.OverrideMass,m.OverrideCenterOfMass,m.OverrideMomentsOfInertia});
  if(d is IPartDoc)partPropsCache[propKey]=result; return result;
 }
 static object Faces(IBody2 b) {
  var list=new List<object>();
  foreach(var f in Arr(b.GetFaces()).Cast<IFace2>()){
    var s=(ISurface)f.GetSurface();
    if(s.IsCylinder()){
      var a=(double[])s.CylinderParams;
      list.Add(D("kind","cylinder","p_mm",Sc(V(a),1000),"n",V(a,3),"radius_mm",a[6]*1000,"area_mm2",f.GetArea()*1e6));
    } else if(s.IsPlane()){
      var a=(double[])s.PlaneParams;list.Add(D("kind","plane","p_mm",Sc(V(a,3),1000),"n",V(a),"area_mm2",f.GetArea()*1e6));
    }
  }
  return list;
 }
 static Dictionary<string,List<Dictionary<string,object>>> partFaceCache=new Dictionary<string,List<Dictionary<string,object>>>();
 static object FacesAtPart(IComponent2 c) {
   var key=c.GetPathName();
   if(!partFaceCache.ContainsKey(key))partFaceCache[key]=((IEnumerable<object>)Faces(Body(c))).Cast<Dictionary<string,object>>().ToList();
   var tr=At(c);
   return partFaceCache[key].Select(r=>{
     var z=new Dictionary<string,object>(r);
     var x=(double[])r["p_mm"];
     var n=(double[])r["n"];
     z["p_mm"]=Enumerable.Range(0,3).Select(k=>1000*tr[9+k]+x[0]*tr[k]+x[1]*tr[3+k]+x[2]*tr[6+k]).ToArray();
     z["n"]=Enumerable.Range(0,3).Select(k=>n[0]*tr[k]+n[1]*tr[3+k]+n[2]*tr[6+k]).ToArray();
     return z;
   }).ToArray();
 }
 static byte[] Shared(string p){
  using(var f=new FileStream(p,FileMode.Open,FileAccess.Read,FileShare.ReadWrite|FileShare.Delete))
  using(var m=new MemoryStream()){f.CopyTo(m);return m.ToArray();}
 }
 static string[] Ref(string p){return Arr(sw.GetDocumentDependencies2(p,false,false,false)).Where((x,i)=>i%2==1).Cast<string>().Distinct().ToArray();}
 static string[] Row(string s){return s.Split('\t');}
 static double[] Identity(){return new[]{1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0};}
 static object Baseline(string path,int mode) {
   var d=Open(path,true); bool opened=own;
   try{
    var items=Comps(d).Select(c=>D("name",c.Name2,"path",c.GetPathName(),"transform",At(c),
      "box",Bounds(SolidAt(c)),"properties",mode==0?Properties((IModelDoc2)c.GetModelDoc2()):null)).ToArray();
    return D("path",path,"components",items,"mass",Properties(d),"refs",Ref(path));
   }
   finally{if(opened)sw.CloseDoc(d.GetTitle());}
 }
 static double Lower(double[] a,double[] b){double ss=0;for(int i=0;i<3;i++){double u=System.Math.Max(0,System.Math.Max(a[i]-b[i+3],b[i]-a[i+3]));ss+=u*u;}return System.Math.Sqrt(ss);}
 static object Intersection(IBody2 a,IBody2 b) {
   int err;var res=Arr(((IBody2)a.Copy()).Operations2((int)swBodyOperationType_e.SWBODYINTERSECT,b.Copy(),out err));
   var solids=res.Cast<IBody2>().ToArray();
   var v=solids.Sum(q=>((double[])q.GetMassProperties(1))[3]*1e9);
   var result=D("volume_mm3",v,"boolean_code",err);
   if(v>1e-6)result.Add("intersection_pieces",solids.Select(s=>{
      var q=(double[])s.GetMassProperties(1);
      return D("volume_mm3",q[3]*1e9,"centroid_mm",Sc(V(q),1000),"box_mm",Bounds(s));
   }).ToArray());
   return result;
 }
 static object Gap(IModelDoc2 d,string a,string b,IComponent2 c,IComponent2 e){
   object p,q;var x=d.ClosestDistance(c,e,out p,out q);
   return D("pair",new[]{a,b},"distance_mm",x<0?(object)null:1000*x,"a_xyz_mm",p==null?null:Sc((double[])p,1000),"b_xyz_mm",q==null?null:Sc((double[])q,1000));
 }
 static IBody2 Stock(string[] s){
   var a=s.Skip(2).Select(Num).ToArray();
   if(s[1]=="cyl")return (IBody2)Mod.CreateBodyFromCyl(Sc(V(a),.001).Concat(V(a,3)).Concat(Sc(a.Skip(6).ToArray(),.001)).ToArray());
   var b=(IBody2)Mod.CreateBodyFromBox3(new[]{0.0,0.0,0.0,0.0,0.0,1.0}.Concat(Sc(a.Skip(12).ToArray(),.001)).ToArray());
   Need(b.ApplyTransform(TF(a.Skip(3).Take(9).Concat(Sc(V(a),.001)).Concat(new[]{1.0,0.0,0.0,0.0}).ToArray())),"Box transform");
   return b;
 }
 static void Parts(string table,string folder){
   var sets=new Dictionary<string,List<string[]>>();
   List<string[]> q=null;
   foreach(var row in File.ReadAllLines(table).Where(x=>x.Trim()!="")){
     var s=Row(row);
     if(s[0]=="part"){q=new List<string[]>();sets.Add(s[1],q);}else q.Add(s);
   }
   foreach(var item in sets){
     var file=Path.Combine(folder,item.Key+".SLDPRT"); if(File.Exists(file))continue;
     Console.Error.WriteLine("Stock "+item.Key);
     var d=(IModelDoc2)sw.NewDocument(@"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\Part.PRTDOT",0,0,0);
     try{
       var b=Stock(item.Value[0]);
       foreach(var s in item.Value.Skip(1)){
         int err;var op=s[0]=="+"?swBodyOperationType_e.SWBODYADD:swBodyOperationType_e.SWBODYCUT;
         var res=Arr(b.Operations2((int)op,Stock(s),out err));
         Need(err==0&&res.Length==1,"Stock boolean "+item.Key+" "+err+" "+res.Length);b=(IBody2)res[0];
       }
       var f=(IFeature)((IPartDoc)d).CreateFeatureFromBody3(b,false,0); Need(f!=null,"Native part "+item.Key);
       f.Name=item.Key+" research solid";Save(d,file);
     }finally{sw.CloseDoc(d.GetTitle());}
   }
 }
 static object Pose(string task,string output,string tag,string seed,IModelDoc2 shared=null){
   var layout=Path.Combine(task,tag+".tsv");
   var table=File.ReadAllLines(layout).Select(Row).ToArray();
   var file=Path.Combine(output,tag+".SLDASM");var folder=Path.Combine(output,"Parts");
   var copy=table.First(x=>x[0]=="source")[1];
   if(shared==null&&!File.Exists(file)){
    File.WriteAllBytes(file,Shared(copy));
    foreach(var p in Ref(copy)){
      if(string.Equals(Path.GetDirectoryName(p),folder,StringComparison.OrdinalIgnoreCase))continue;
      var newName=Path.Combine(folder,"E5_"+Path.GetFileName(p));
      if(!File.Exists(newName))File.WriteAllBytes(newName,Shared(p));
      Need(sw.ReplaceReferencedDocument(file,p,newName),"Isolate "+Path.GetFileName(p));
    }
   }
    if(shared==null)foreach(var row in table.Where(x=>x[0]=="replace")){
      var oldPath=Path.Combine(folder,row[1]+".SLDPRT");
      var newPath=Path.Combine(folder,row[2]+".SLDPRT");
      Need(sw.ReplaceReferencedDocument(file,oldPath,newPath),"Change isolated dependency "+row[1]);
    }
   Console.Error.WriteLine(tag+" opening reframe");
   var d=shared==null?Open(file,false):shared;
   try{
    int er=0;sw.ActivateDoc3(d.GetTitle(),false,0,ref er);
    var a=(IAssemblyDoc)d;
    a.ResolveAllLightWeightComponents(false);
    var comps=Comps(d).ToDictionary(c=>c.Name2.StartsWith("E5_")?c.Name2.Substring(3):c.Name2);
    var by=new Dictionary<string,IComponent2>();
    var view=(IModelView)d.ActiveView; var old=sw.CommandInProgress;
    try{
      view.EnableGraphicsUpdate=false;sw.CommandInProgress=true;
      var moves=new List<Tuple<IComponent2,double[],string>>();
      foreach(var row in table.Where(x=>x[0]=="base")){
        IComponent2 c; if(!comps.TryGetValue(row[1],out c)) c=comps[row[1].Replace("C3_AuxFit_Carrier","C3_Aux_outboard_carrier")]; by[row[2]]=c;
        var tf=row.Skip(3).Select(Num).ToArray();
        if(tf.Zip(At(c),(x,y)=>System.Math.Abs(x-y)).Max()<1e-10)continue;
        moves.Add(Tuple.Create(c,tf,row[2]));
      }
      d.ClearSelection2(true);
      foreach(var t in moves)Need(t.Item1.Select4(true,null,false),"Select float "+t.Item3);
      if(moves.Count>0)a.UnfixComponent();
      foreach(var t in moves){
        if(t.Item1.IsFixed())Fix(d,t.Item1,false);
        t.Item1.Transform2=TF(t.Item2);
        Need(t.Item2.Zip(At(t.Item1),(x,y)=>System.Math.Abs(x-y)).Max()<1e-8,"Pose transform "+t.Item3);
      }
      d.ClearSelection2(true);
      foreach(var t in moves)Need(t.Item1.Select4(true,null,false),"Select fix "+t.Item3);
      if(moves.Count>0)a.FixComponent();
      foreach(var t in moves)if(!t.Item1.IsFixed())Fix(d,t.Item1,true);
      foreach(var row in table.Where(x=>x[0]=="hide")){
        var c=by[row[1]];
        c.SetSuppression2((int)swComponentSuppressionState_e.swComponentSuppressed);by.Remove(row[1]);
      }
      foreach(var row in table.Where(x=>x[0]=="add")){
        var pth=Path.GetFullPath(Path.Combine(folder,row[2]+".SLDPRT"));
        if(sw.GetOpenDocumentByName(pth)==null)Open(pth,true);
        sw.ActivateDoc3(d.GetTitle(),false,0,ref er);
        var c=(IComponent2)a.AddComponent5(pth,0,"",false,"",0,0,0);
        Need(c!=null,"Insert "+row[1]+" at "+pth+" active "+((IModelDoc2)sw.ActiveDoc).GetTitle()+" activation "+er);
        var tf=row.Skip(3).Select(Num).ToArray();
        Fix(d,c,false);c.Transform2=TF(tf);Fix(d,c,true);by.Add(row[1],c);
      }
    }finally{view.EnableGraphicsUpdate=true;sw.CommandInProgress=old;}
    d.ClearSelection2(true);d.ForceRebuild3(false);
    var ids=by.ToDictionary(t=>t.Value.Name2,t=>t.Key);
    var activeKeys=new HashSet<string>(table.Where(r=>r[0]=="measure"||r[0]=="faces").SelectMany(r=>r.Skip(1)));
    var all=by.Where(t=>activeKeys.Contains(t.Key)).ToDictionary(t=>t.Key,t=>SolidAt(t.Value));
    var boxes=all.ToDictionary(t=>t.Key,t=>Bounds(t.Value));
    var manager=a.InterferenceDetectionManager;
    manager.TreatCoincidenceAsInterference=false;
    var hits=new List<object>();
    try{
      foreach(var hit in Arr(manager.GetInterferences()).Cast<IInterference>())
        hits.Add(D("pair",Arr(hit.Components).Cast<IComponent2>().Select(c=>ids[c.Name2]).ToArray(),
          "volume_mm3",hit.Volume*1e9));
    }finally{manager.Done();}
    Console.Error.WriteLine(tag+" interference "+hits.Count);
    var pairs=new List<object>();
    foreach(var row in table.Where(x=>x[0]=="measure")){
      if(!by.ContainsKey(row[1])||!by.ContainsKey(row[2]))continue;
      var res=(Dictionary<string,object>)Gap(d,row[1],row[2],by[row[1]],by[row[2]]);
      var volume=Lower(boxes[row[1]],boxes[row[2]])>.0001 ? D("volume_mm3",0.0,"boolean_code",0)
        : (Dictionary<string,object>)Intersection(all[row[1]],all[row[2]]);
      foreach(var x in volume)res.Add(x.Key,x.Value);
      pairs.Add(res);
    }
    Console.Error.WriteLine(tag+" exact pairs "+pairs.Count);
    var details=new Dictionary<string,object>();
    foreach(var row in table.Where(x=>x[0]=="faces")){
      if(!by.ContainsKey(row[1]))continue;
      details.Add(row[1],D("box_mm",boxes[row[1]],"faces",FacesAtPart(by[row[1]]),
        "transform",At(by[row[1]]),"properties",Properties((IModelDoc2)by[row[1]].GetModelDoc2())));
    }
    Console.Error.WriteLine(tag+" details "+details.Count);
    d.ShowNamedView2("*Isometric",7);d.ViewZoomtofit2();d.GraphicsRedraw2();
    if(shared==null)Save(d,file);
    else {
      int se=0,swarn=0;
      Need(d.Extension.SaveAs(file,0,3,null,ref se,ref swarn)&&se==0,"Save isolated pose "+tag+" "+se);
    }
    Console.Error.WriteLine(tag+" saved native");
    if(new[]{"E5_H_100","E5_H_213","E5_H_233","E5_H_244","E5_H_254","E5_H_264","E5_H_295","E5_H_377","E5_H_393"}.Contains(tag)||!tag.StartsWith("E5_H_"))d.SaveBMP(Path.Combine(task,tag+".bmp"),1120,820);
    return D("id",tag,"filename",file,"references",Ref(file),"num_unsuppressed",by.Count,"hits",hits,"pairs",pairs,
      "bounds_mm",boxes,"features",details,"mass",Properties(d));
   }finally{if(shared==null)sw.CloseDoc(d.GetTitle());}
 }
 static object Local(string task,string output,string tag){
   var table=File.ReadAllLines(Path.Combine(task,tag+".tsv")).Select(Row).ToArray();
   var folder=Path.Combine(output,"Parts");
   string file=Path.Combine(output,tag+".SLDASM");
   var d=(IModelDoc2)sw.NewDocument(@"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\Assembly.ASMDOT",0,0,0);
   Need(d!=null,"SolidWorks NewDocument returned null for "+tag);
   var a=(IAssemblyDoc)d; var roles=new Dictionary<string,IComponent2>();
   try{
     InsertLocalParts(d,a,roles,table,folder);
     var nativeSolids=roles.ToDictionary(x=>x.Key,x=>SolidAt(x.Value));
     var limits=nativeSolids.ToDictionary(x=>x.Key,x=>Bounds(x.Value));
     var gaps=new List<object>();
     foreach(var row in table.Where(t=>t[0]=="measure")){
       var p=roles[row[1]];var q=roles[row[2]];
       if(tag.StartsWith("C3_AuxFit_"))Console.Error.WriteLine(tag+" pair "+row[1]+" / "+row[2]);
       var g=(Dictionary<string,object>)Gap(d,row[1],row[2],p,q);
       var b=Lower(limits[row[1]],limits[row[2]])>.0001?D("volume_mm3",0.0,"boolean_code",0):
         (Dictionary<string,object>)Intersection(nativeSolids[row[1]],nativeSolids[row[2]]);
       foreach(var x in b)g[x.Key]=x.Value;
       gaps.Add(g);
     }
     var bodies=roles.ToDictionary(x=>x.Key,x=>D("bounds_mm",limits[x.Key],"faces",Faces(nativeSolids[x.Key]),
       "properties",Properties((IModelDoc2)x.Value.GetModelDoc2()),"transform",At(x.Value)));
     d.ClearSelection2(true);d.ShowNamedView2("*Isometric",7);d.ViewZoomtofit2();d.GraphicsRedraw2();
     Save(d,file);d.SaveBMP(Path.Combine(task,tag+".bmp"),1120,840);
     return D("id",tag,"file",file,"refs",Ref(file),"pairs",gaps,"bodies",bodies);
   }finally{sw.CloseDoc(d.GetTitle());}
 }
 static object CloseStudyDocuments(string output){
   var found=new List<string>();
   foreach(var item in Arr(sw.GetDocuments())) {
     var d=(IModelDoc2)item;
     var p=d.GetPathName();
     if(!p.StartsWith(output+Path.DirectorySeparatorChar,StringComparison.OrdinalIgnoreCase))continue;
     if(d.GetSaveFlag())continue;
     found.Add(p);
     sw.CloseDoc(d.GetTitle());
   }
   return found.ToArray();
 }
 public static object Run(string task,string mode){
   var isolated=System.Environment.GetEnvironmentVariable("PARAXIS_C3_COM_ISOLATED")=="1";
   sw=isolated?(ISldWorks)Activator.CreateInstance(Type.GetTypeFromProgID("SldWorks.Application")):
               (ISldWorks)Marshal.GetActiveObject("SldWorks.Application");
   Console.Error.WriteLine("SolidWorks process "+sw.GetProcessID());
   if(isolated)Need(sw.GetProcessID()!=24704,"Isolated activation returned the original app");

   var a=File.ReadAllLines(Path.Combine(task,"locations.txt"));
   if(mode=="Clean")return CloseStudyDocuments(a[3]);
   if(mode=="Seed")return Seed(task,a[3]);
   if(mode=="Read")return Baseline(a[0],0);
   if(mode=="Read159")return Baseline(a[1],1);
   if(mode=="Read1089")return Baseline(a[2],1);
   Directory.CreateDirectory(Path.Combine(a[3],"Parts"));
   if(mode.StartsWith("Sweep"))return Sweep(task,a[3],mode);
   if(mode=="Parts"){Parts(Path.Combine(task,"Stock.tsv"),Path.Combine(a[3],"Parts"));return true;}
   if(mode.StartsWith("C3_H")||mode.StartsWith("C3_Foot_")||mode.StartsWith("C3_AuxFit_")||mode.StartsWith("C3_Top_")||mode.StartsWith("E5_F_"))return Local(task,a[3],mode);
   return Pose(task,a[3],mode,a[0]);
 }
static object Sweep(string task,string output,string label) {
  var rows=File.ReadAllLines(Path.Combine(task,label=="SweepAnkle"?"FootSweep.tsv":"Sweep.tsv")).Select(Row).ToArray();
  var pairList=rows.Where(x=>x[0]=="pair").Select(x=>new[]{x[1],x[2]});
  var bodyRows=rows.Where(x=>x[0]=="body");
  if(label=="SweepTrack"){
     pairList=pairList.Where(x=>x[0]=="body_track"&&x[1]=="L.G2_L1");
     bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_T_"));
  } else if(label=="SweepUpper") {
     pairList=pairList.Where(x=>x.All(k=>k=="body_track"||k.EndsWith("_L1")||k.EndsWith("_L4")||
       k.EndsWith("_L2")||k.EndsWith("_L3")||k.EndsWith(".L1")||k.EndsWith(".L4")||k.EndsWith(".L2")||k.EndsWith(".L3")));
     bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_U_")||x[1].StartsWith("E5_V_")||x[1].StartsWith("E5_S_"));
  } else if(label=="SweepHorizontalUpper") {
     pairList=pairList.Where(x=>x[0]=="body_track");
     bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_H_"));
  } else if(label=="SweepSegment"||label=="SweepRight"||label=="SweepRegress") {
     var keys=new[]{"input2","DP","input1","CPE","sole","main_wheel","aux_tire","C_envelope","aux_carrier"};
     pairList=pairList.Where(x=>x.All(k=>keys.Contains(k.Split('.').Last()))||label=="SweepRegress"&&x[0]=="body_track");
     if(label=="SweepRegress")bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_R_"));
     else {
       int start=label=="SweepSegment"?213:295;
       int end=label=="SweepSegment"?255:393;
       bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_H_")&&(int.Parse(x[1].Substring(5))>=start&&int.Parse(x[1].Substring(5))<=end));
     }
  }
  var pairs=pairList.ToArray();
  var used=new HashSet<string>(pairs.SelectMany(x=>x));
  var moving=bodyRows.Where(x=>used.Contains(x[2])).ToArray();
  var library=new Dictionary<string,IBody2>();
  var documents=new List<string>();
  sw.DocumentVisible(false,1);
  try {
    foreach(var stem in moving.Select(x=>x[3]).Distinct()) {
      var part=Path.Combine(output,"Parts",stem+".SLDPRT");
      Console.Error.WriteLine(label+" load "+stem);
      var doc=Open(part,true);
      if(own)documents.Add(doc.GetTitle());
      library.Add(stem,(IBody2)PartBodies(doc).Single().Copy());
    }
    int kept=0;
    var profiles=new List<object>();
    foreach(var group in moving.GroupBy(x=>x[1])) {
      if(label=="SweepFocus" && !group.Key.StartsWith("E5_U_") && !group.Key.StartsWith("E5_S_")) {
        int ix;
        if(!group.Key.StartsWith("E5_H_")||!int.TryParse(group.Key.Substring(5),out ix))continue;
        if(!((ix>=210&&ix<=267)||(ix>=294&&ix<=298)||(ix>=375&&ix<=393)||ix==100))
          continue;
      }
      var models=new Dictionary<string,IBody2>();
      var bounds=new Dictionary<string,double[]>();
      foreach(var item in group) {
        var b=(IBody2)library[item[3]].Copy();
        Need(b.ApplyTransform(TF(item.Skip(4).Select(Num).ToArray())),"Sweep transform "+group.Key+"/"+item[2]);
        models[item[2]]=b;
        bounds[item[2]]=Bounds(b);
      }
      var readings=new List<object>();
      foreach(var p in pairs) {
        if(!models.ContainsKey(p[0])||!models.ContainsKey(p[1]))continue;
        double lower=Lower(bounds[p[0]],bounds[p[1]]);
        // A separating bounding-box slab proves these native solids disjoint.
        // Where they can overlap, call the SolidWorks Parasolid body Boolean.
        var b=lower>1e-7?D("volume_mm3",0.0,"boolean_code",null):
                        (Dictionary<string,object>)Intersection(models[p[0]],models[p[1]]);
        b.Add("pair",p);
        b.Add("exact_positive_overlap_test",lower<=1e-7);
        b.Add("aabb_lower_mm",lower);
        readings.Add(b);
      }
      profiles.Add(D("id",group.Key,"pairs",readings));
      if(++kept%10==0)Console.Error.WriteLine(label+" checked "+kept+" poses");
      if(kept%24==0)GC.Collect();
    }
    return profiles;
  } finally {
    foreach(var d in documents)sw.CloseDoc(d);
    sw.DocumentVisible(true,1);
  }
}

static object Seed(string task,string output) {
  var file=Path.Combine(output,"E5_H_254.SLDASM");
  var doc=Open(file,true);
  var opened=own;
  try {
    var rows=Comps(doc).Where(c=>c.GetSuppression()!=0)
      .Select(c=>D("name",c.Name2,"path",c.GetPathName(),"transform",At(c))).ToArray();
    return D("file",file,"components",rows);
  } finally {
    if(opened)sw.CloseDoc(doc.GetTitle());
  }
}

static IModelDoc2 sharedPoseDoc;
 public static object SharedPose(string task,string mode) {
   if(sw==null)sw=(ISldWorks)Activator.CreateInstance(Type.GetTypeFromProgID("SldWorks.Application"));
   var a=File.ReadAllLines(Path.Combine(task,"locations.txt"));
   if(mode=="SHARED_OPEN"){
     var seed=Path.Combine(a[3],"E5_seed_254_aux_short.SLDASM");
     var work=Path.Combine(a[3],"E5_working_reference.SLDASM");
     File.WriteAllBytes(work,Shared(seed));
     var parts=Path.Combine(a[3],"Parts");
     Need(sw.ReplaceReferencedDocument(work,Path.Combine(parts,"E5_C3_Aux_outboard_carrier.SLDPRT"),
          Path.Combine(parts,"E5_C3_AuxFit_Carrier.SLDPRT")),"Shared study carrier reference");
     sharedPoseDoc=Open(work,false);
     return true;
   }
   if(mode=="SHARED_CLOSE"){
     if(sharedPoseDoc!=null)sw.CloseDoc(sharedPoseDoc.GetTitle());
     sharedPoseDoc=null;
     return true;
   }
   Need(sharedPoseDoc!=null,"Open a shared study seed");
   return Pose(task,a[3],mode,a[0],sharedPoseDoc);
 }
 static void InsertLocalParts(IModelDoc2 model,IAssemblyDoc assembly,Dictionary<string,IComponent2> roles,
                              string[][] table,string folder) {
   var adds=table.Where(x=>x[0]=="add").ToArray();
   var paths=adds.Select(x=>Path.GetFullPath(Path.Combine(folder,x[2]+".SLDPRT"))).ToArray();
   var transforms=adds.SelectMany(x=>x.Skip(3).Select(Num)).ToArray();
   var coordinates=adds.Select(x=>"").ToArray();
   var built=Arr(assembly.AddComponents3(paths,transforms,coordinates)).Cast<IComponent2>().ToArray();
   Need(built.Length==adds.Length,"Number of inserted components "+built.Length+" expected "+adds.Length);
   for(int i=0;i<adds.Length;i++){
     var row=adds[i];
     var c=built[i];
     var tf=row.Skip(3).Select(Num).ToArray();
     Need(c!=null&&string.Equals(c.GetPathName(),paths[i],StringComparison.OrdinalIgnoreCase),
          "Inserted reference "+row[1]);
     Fix(model,c,false);
     c.Transform2=TF(tf);
     Need(tf.Zip(At(c),(a,b)=>System.Math.Abs(a-b)).Max()<1e-8,"Local pose readback "+row[1]);
     Fix(model,c,true);
     roles.Add(row[1],c);
   }
 }
}
