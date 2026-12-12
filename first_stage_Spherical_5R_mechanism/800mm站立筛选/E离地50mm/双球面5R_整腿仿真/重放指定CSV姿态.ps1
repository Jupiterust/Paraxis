param(
    [ValidateSet('forward','back','extend','squat')][string]$Path='extend',
    [double]$DistanceMm=0,
    [string]$SolidWorksInstall='E:/Apps/Solidwork/SOLIDWORKS',
    [string]$SaveCopy
)
$ErrorActionPreference='Stop'
$native=Join-Path $PSScriptRoot 'Paraxis_Dual5R_FullLeg_Standing.SLDASM'
$drive=Join-Path $PSScriptRoot '整腿_连续姿态驱动.jsonl'
$row=$null
foreach($line in [IO.File]::ReadLines($drive)){
    $q=$line | ConvertFrom-Json
    if($q.path -eq $Path -and [Math]::Abs($q.s_mm-$DistanceMm) -lt 1e-7){$row=$q;break}
}
if($null -eq $row){throw 'Selected position is not a 1 mm CSV sample. Check the recorded path bounds.'}
if($SaveCopy){
    $SaveCopy=[IO.Path]::GetFullPath($SaveCopy)
    if([IO.Path]::GetExtension($SaveCopy) -ne '.SLDASM' -or (Test-Path -LiteralPath $SaveCopy)){
        throw 'SaveCopy must end with .SLDASM and use a new filename.'
    }
}
$dll=Join-Path $SolidWorksInstall 'SolidWorks.Interop.sldworks.dll'
Add-Type -Path $dll
$source=@"
using System;
using System.IO;
using System.Globalization;
using System.Collections.Generic;
using System.Runtime.InteropServices;
using SolidWorks.Interop.sldworks;

public static class ReplayParaxis {
    static void Need(bool valid,string description){
        if(!valid) throw new InvalidOperationException(description);
    }
    public static void Place(string source,string output,Dictionary<string,double[]> targets,Dictionary<string,string> roles){
        var sw=(ISldWorks)Marshal.GetActiveObject("SldWorks.Application");
        int e=0,w=0;
        IModelDoc2 model;
        if (!string.IsNullOrEmpty(output)){
            // Open the master read-only and save a copy with its resolved reference paths.
            var master=(IModelDoc2)sw.GetOpenDocumentByName(source);
            bool openedHere=master==null;
            if(openedHere)master=(IModelDoc2)sw.OpenDoc6(source,2,3,"",ref e,ref w);
            Need(master!=null&&(openedHere?e==0:true),"Open standing master, code "+e);
            Need(master.Extension.SaveAs(output,0,3,null,ref e,ref w)&&e==0,"Save pose copy, code "+e);
            if(openedHere)sw.CloseDoc(master.GetTitle());
            model=(IModelDoc2)sw.OpenDoc6(output,2,1,"",ref e,ref w);
        } else {
            Need(sw.GetOpenDocumentByName(source)==null,"Close the standing master first, or use -SaveCopy");
            model=(IModelDoc2)sw.OpenDoc6(source,2,3,"",ref e,ref w);
        }
        Need(model!=null&&e==0,"Open pose document, code "+e);
        sw.ActivateDoc3(model.GetTitle(),false,0,ref e);
        var ass=(IAssemblyDoc)model;
        var math=(IMathUtility)sw.GetMathUtility();
        foreach(var obj in (Array)ass.GetComponents(false)){
            var c=(IComponent2)obj;
            var id=roles[c.Name2]; var wanted=targets[id];
            var tf=(double[])c.Transform2.ArrayData;
            double difference=0;
            for(int i=0;i<12;i++)difference=Math.Max(difference,Math.Abs(tf[i]-wanted[i]));
            if(difference<=1e-10)continue;
            model.ClearSelection2(true); Need(c.Select4(false,null,false),"Select "+id); ass.UnfixComponent();
            c.Transform2=(MathTransform)math.CreateTransform(wanted);
            model.ClearSelection2(true); Need(c.Select4(false,null,false),"Select "+id); ass.FixComponent();
            tf=(double[])c.Transform2.ArrayData;
            for(int i=0;i<12;i++)Need(Math.Abs(tf[i]-wanted[i])<1e-8,"Pose read-back "+id);
        }
        model.ClearSelection2(true);model.ForceRebuild3(false);model.ViewZoomtofit2();model.GraphicsRedraw2();
        if(!string.IsNullOrEmpty(output))Need(model.Extension.SaveAs(output,0,1,null,ref e,ref w)&&e==0,"Save pose "+e);
    }
}
"@
Add-Type -TypeDefinition $source -ReferencedAssemblies $dll
$map=[Collections.Generic.Dictionary[string,string]]::new()
$keys=(Get-Content -LiteralPath (Join-Path $PSScriptRoot '整腿_原生组件映射.json') -Raw -Encoding UTF8) | ConvertFrom-Json
foreach($p in $keys.PSObject.Properties){$map.Add($p.Value,$p.Name)}
$targets=[Collections.Generic.Dictionary[string,double[]]]::new()
foreach($p in $row.transforms.PSObject.Properties){$targets.Add($p.Name,[double[]]$p.Value)}
[ReplayParaxis]::Place($native,$SaveCopy,$targets,$map)
