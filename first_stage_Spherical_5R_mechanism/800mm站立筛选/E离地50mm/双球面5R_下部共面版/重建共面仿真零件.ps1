param([string]$InputPath = '',
      [Parameter(Mandatory=$true)][string]$OutputFolder,
      [string]$SolidWorksInstall = 'E:/Apps/Solidwork/SOLIDWORKS')
$ErrorActionPreference='Stop'
if(-not $InputPath){$InputPath=Join-Path $PSScriptRoot '共面_杆件轮廓.tsv'}
$InputPath=[IO.Path]::GetFullPath($InputPath)
$OutputFolder=[IO.Path]::GetFullPath($OutputFolder)
if(Test-Path -LiteralPath $OutputFolder){throw 'Use a new output folder to preserve released simulation files.'}
$dll=@((Join-Path $SolidWorksInstall 'SolidWorks.Interop.sldworks.dll'),(Join-Path $SolidWorksInstall 'SolidWorks.Interop.swconst.dll'))
Add-Type -Path $dll
$code=@"
using System;
using System.Collections.Generic;
using System.Linq;
using System.IO;
using System.Globalization;
using System.Runtime.InteropServices;
using SolidWorks.Interop.sldworks;
using SolidWorks.Interop.swconst;

public static class PhiCad
{
    static ISldWorks app;
    static IMathUtility MathApi { get {return (IMathUtility)app.GetMathUtility();} }
    static IModeler Modeler { get {return (IModeler)app.GetModeler();} }
    static readonly string[] Moving = {"output_flange-2","output_flange-3","output2-1","output3-1"};
    static readonly string[][] Pairs = {
        new [] {"joint_motor-1","output_flange-2"}, new [] {"output_flange-2","output2-1"},
        new [] {"output2-1","output3-1"}, new [] {"output_flange-3","output3-1"},
        new [] {"joint_motor-2","output_flange-3"}
    };

    public static object[] Arr(object input)
    {
        var a=input as Array;
        return a==null ? new object[0] : a.Cast<object>().ToArray();
    }
    static Dictionary<string,object> Record(params object[] a)
    {
        var d=new Dictionary<string,object>();
        for(int i=0;i<a.Length;i+=2) d.Add((string)a[i],a[i+1]);
        return d;
    }
    static double[] V(double[] a,int n=0) {return a.Skip(n).Take(3).ToArray();}
    static double[] Sc(double k,double[] a) {return a.Select(x=>k*x).ToArray();}
    static double[] Plus(double[] a,double[] b) {return a.Zip(b,(x,y)=>x+y).ToArray();}
    static double[] Minus(double[] a,double[] b) {return Plus(a,Sc(-1,b));}
    static double Dot(double[] a,double[] b) {return a.Zip(b,(x,y)=>x*y).Sum();}
    static double Norm(double[] a) {return Math.Sqrt(Dot(a,a));}
    static double[] Unit(double[] a) {return Sc(1/Norm(a),a);}
    static double[] Cross(double[] a,double[] b) {return new [] {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
    static double[] Rotate(double[] r,double[] v) {return Plus(Plus(Sc(v[0],V(r)),Sc(v[1],V(r,3))),Sc(v[2],V(r,6)));}
    static double[] InverseRotate(double[] r,double[] v) {return new [] {Dot(V(r),v),Dot(V(r,3),v),Dot(V(r,6),v)};}
    static double[] ToLocal(double[] r,double[] point) {return InverseRotate(r,Minus(point,V(r,9)));}
    static MathTransform CreateTransform(double[] r) {return (MathTransform)MathApi.CreateTransform(r);}
    static double[] Tf(IComponent2 c) {return (double[])c.Transform2.ArrayData;}
    static bool NearAxis(double[] a,double[] b) {return Math.Abs(Dot(a,b))>0.999999;}
    static string Role(string name) {return name.Substring(0,name.IndexOf("_WS",StringComparison.OrdinalIgnoreCase)).ToLowerInvariant()+name.Substring(name.LastIndexOf('-'));}
    static bool SamePair(string[] p,string[] q) {return p.Length==2 && q.Length==2 && p.All(q.Contains);}

    static ISldWorks Connect()
    {
        try {return (ISldWorks)Marshal.GetActiveObject("SldWorks.Application");}
        catch(COMException) {return (ISldWorks)Activator.CreateInstance(Type.GetTypeFromProgID("SldWorks.Application",true));}
    }

    static IModelDoc2 Open(string file,bool readOnly)
    {
        var doc=(IModelDoc2)app.GetOpenDocumentByName(file);
        if(doc!=null) return doc;
        int err=0,warn=0;
        doc=(IModelDoc2)app.OpenDoc6(file,Path.GetExtension(file).Equals(".sldasm",StringComparison.OrdinalIgnoreCase) ? 2 : 1,
            readOnly?3:1,"",ref err,ref warn);
        if(doc==null || err!=0) throw new Exception("Open "+file+" code "+err+" warning "+warn);
        return doc;
    }

    static void Activate(IModelDoc2 d)
    {
        int e=0;
        if(app.ActivateDoc3(d.GetTitle(),false,0,ref e)==null) throw new Exception("Activate "+d.GetTitle()+" code "+e);
    }

    static readonly double[] Z={0,0,1};
    static readonly double[] Y={0,1,0};
    static double Num(string x){return double.Parse(x,CultureInfo.InvariantCulture);}
    static IModelDoc2 NewPart()
    {
        return (IModelDoc2)app.NewDocument(@"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\Part.PRTDOT",0,0,0);
    }
    static void Need(bool okay,string text) {if(!okay)throw new Exception(text);}
    static void Log(string msg){Console.Error.WriteLine(msg);}
    static void SaveAs(IModelDoc2 d,string path,int options)
    {
        int e=0,w=0;
        Need(d.Extension.SaveAs(path,0,options,null,ref e,ref w)&&e==0,"Save native "+path+", "+e+" / "+w);
    }
    static double[] P(double a,double b,double c){return new[]{a,b,c};}
    sealed class LegPart
    {
        public string Role, Motion;
        public double[] Color;
        public List<string[]> Shapes = new List<string[]>();
    }
    static LegPart[] ReadLegParts(string data)
    {
        var parts=new List<LegPart>();
        foreach(var line in File.ReadAllLines(data))
        {
            if(string.IsNullOrWhiteSpace(line))continue;
            var x=line.Split('\t');
            if(x[0]=="part")
                parts.Add(new LegPart{Role=x[1],Motion=x[2],Color=x.Skip(3).Select(Num).ToArray()});
            else parts.Last().Shapes.Add(x);
        }
        return parts.ToArray();
    }
    static IBody2 LegShape(string[] line)
    {
        var q=line.Skip(2).Select(Num).ToArray();
        if(line[1]=="cyl")
            return (IBody2)Modeler.CreateBodyFromCyl(Sc(.001,V(q)).Concat(V(q,3)).Concat(q.Skip(6).Select(x=>x*.001)).ToArray());
        var solid=(IBody2)Modeler.CreateBodyFromBox3(P(0,0,0).Concat(Z).Concat(q.Skip(12).Select(x=>x*.001)).ToArray());
        var tf=q.Skip(3).Take(9).Concat(Sc(.001,V(q))).Concat(new[]{1.0,0.0,0.0,0.0}).ToArray();
        Need(solid.ApplyTransform(CreateTransform(tf)),"Orient stock");
        return solid;
    }
    static double Volume(IBody2 b)
    {
        return ((double[])b.GetMassProperties(1.0))[3]*1e9;
    }
    static IBody2 NativeLegSolid(LegPart p)
    {
        var solid=LegShape(p.Shapes[0]);
        for(int j=1;j<p.Shapes.Count;j++)
        {
            var row=p.Shapes[j];
            var add=row[0]=="+";
            int e;
            var b=LegShape(row);
            Need(b!=null,p.Role+" stock "+j);
            var operation=add?swBodyOperationType_e.SWBODYADD:swBodyOperationType_e.SWBODYCUT;
            var results=Arr(solid.Operations2((int)operation,(Body2)b,out e)).Cast<IBody2>().ToArray();
            Need(e==0 && results.Length==1,p.Role+" boolean "+j+" "+row[1]+" expected one connected body, code "+e+", count "+results.Length);
            solid=results[0];
        }
        return solid;
    }
    static string MakeLegPart(string folder,LegPart p,bool replace=false)
    {
        var path=Path.Combine(folder,"CP_R2_FL_"+p.Role+".SLDPRT");
        if(File.Exists(path)&&!replace)return path;
        Log("Build "+p.Role);
        var d=NewPart();
        try
        {
            var native=NativeLegSolid(p);
            Need(native!=null && Volume(native)>0,"Solid volume "+p.Role);
            var f=(IFeature)((IPartDoc)d).CreateFeatureFromBody3((Body2)native,false,0);
            Need(f!=null,p.Role+" native feature");
            f.Name=p.Role+" simulation envelope";
            var prop=d.Extension.CustomPropertyManager[""];
            prop.Add3("Application",30,"Paraxis kinematic envelope, nominal dimensions only",2);
            d.MaterialPropertyValues=p.Color.Concat(new[]{.7,.75,.2,.2,0.0,0.0}).ToArray();
            d.ShowNamedView2("*Isometric",7); d.ViewZoomtofit2();
            SaveAs(d,path,1);
            return path;
        }
        finally{app.CloseDoc(d.GetTitle());}
    }
    public static void Generate(string input,string output)
    {
        app=Connect();
        Directory.CreateDirectory(output);
        foreach(var p in ReadLegParts(input))MakeLegPart(output,p);
    }
}
"@
Add-Type -TypeDefinition $code -ReferencedAssemblies $dll
[PhiCad]::Generate($InputPath,$OutputFolder)