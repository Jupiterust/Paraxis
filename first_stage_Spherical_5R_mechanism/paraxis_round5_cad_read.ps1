param(
    [string]$SolidWorksInstall='E:/Apps/Solidwork/SOLIDWORKS',
    [string]$ProjectRoot=$PSScriptRoot
)
$ErrorActionPreference='Stop'
$base=Join-Path $ProjectRoot '800mm站立筛选/E离地50mm/双球面5R_下部共面版'
$root=Join-Path $ProjectRoot '足轮双构型联合优化/方案B/第五轮_实体与载荷联合/SolidWorks'
[void][IO.Directory]::CreateDirectory($root)
$dll=Join-Path $SolidWorksInstall 'SolidWorks.Interop.sldworks.dll'
Add-Type -Path $dll
$code=@'
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Runtime.InteropServices;
using SolidWorks.Interop.sldworks;

public static class ParaxisReadOnly
{
    static Dictionary<string,object> D(params object[] rows) {
        var d=new Dictionary<string,object>();
        for(int i=0;i<rows.Length;i+=2)d.Add((string)rows[i],rows[i+1]);
        return d;
    }
    static object[] Values(object obj) {
        var a=obj as Array;
        return a==null?new object[0]:a.Cast<object>().ToArray();
    }
    static Dictionary<string,object> Mass(IModelDoc2 doc) {
        var m=(IMassProperty)doc.Extension.CreateMassProperty();
        if(m==null)return null;
        m.UseSystemUnits=true;
        return D("mass_kg",m.Mass,"volume_m3",m.Volume,"density_kg_m3",m.Density,
                 "center_m",m.CenterOfMass,"inertia_about_com_kg_m2",m.GetMomentOfInertia(0),
                 "mass_overridden",m.OverrideMass,"com_overridden",m.OverrideCenterOfMass,
                 "inertia_overridden",m.OverrideMomentsOfInertia);
    }
    static IModelDoc2 Read(ISldWorks sw,string path,out bool opened,out int error,out int warning) {
        error=0;warning=0;
        var model=(IModelDoc2)sw.GetOpenDocumentByName(path);
        opened=model==null;
        if(opened)model=(IModelDoc2)sw.OpenDoc6(path,2,3,"",ref error,ref warning);
        if(model==null)throw new IOException(path+" / "+error+" / "+warning);
        return model;
    }
    public static List<Dictionary<string,object>> Run(string[] paths) {
        var sw=(ISldWorks)Marshal.GetActiveObject("SldWorks.Application");
        var outp=new List<Dictionary<string,object>>();
        foreach(string path in paths) {
            bool fresh;int e,w;
            try {
                var model=Read(sw,path,out fresh,out e,out w);
                try {
                    var asm=(IAssemblyDoc)model;
                    var cs=new List<object>();
                    var mates=new List<object>();
                    var cache=new Dictionary<string,object>();
                    foreach(var c in Values(asm.GetComponents(false)).Cast<IComponent2>()) {
                        var part=(IModelDoc2)c.GetModelDoc2();
                        var p=c.GetPathName();
                        var config=c.ReferencedConfiguration;
                        var key=p+"|"+config;
                        if(!cache.ContainsKey(key)&&part!=null) {
                            string material="",database="";
                            if(part is IPartDoc)
                                material=((IPartDoc)part).GetMaterialPropertyName2(config,out database);
                            try {
                                cache[key]=D("active_configuration",part.ConfigurationManager.ActiveConfiguration.Name,
                                    "requested_configuration",config,"material",material,"material_database",database,"numbers",Mass(part));
                            }
                            catch(Exception ex){cache[key]=D("mass_api_error",ex.Message);}
                        }
                        cs.Add(D("name",c.Name2,"path",p,"reference_configuration",config,"fixed",c.IsFixed(),
                                 "suppression",c.GetSuppression(),"transform",c.Transform2==null?null:c.Transform2.ArrayData,
                                 "properties",cache.ContainsKey(key)?cache[key]:null));
                        foreach(var ma in Values(c.GetMates()).OfType<IMate2>()) {
                            var features=ma as IFeature;
                            mates.Add(D("component",c.Name2,"type",ma.Type,"name",features==null?"":features.Name));
                        }
                    }
                    var collisions=new List<object>();
                    string clashError=null;
                    try {
                        var manager=(IInterferenceDetectionMgr)asm.InterferenceDetectionManager;
                        foreach(var i in Values(manager.GetInterferences()).Cast<IInterference>()) {
                            var names=Values(i.Components).Cast<IComponent2>().Select(c=>c.Name2).ToArray();
                            collisions.Add(D("parts",names,"volume_mm3",i.Volume*1e9,"possibility_flag",i.IsPossibleInterference));
                        }
                    }catch(Exception ex){clashError=ex.Message;}
                    outp.Add(D("path",path,"opened_read_only",fresh,"warning",w,"existing_document_in_memory",!fresh,
                              "components",cs,"mates",mates,"assembly_mass_properties",Mass(model),
                              "interference",collisions,"interference_api_error",clashError));
                }finally{if(fresh)sw.CloseDoc(model.GetTitle());}
            }catch(Exception ex){outp.Add(D("path",path,"error",ex.ToString()));}
        }
        return outp;
    }
}
'@
Add-Type -TypeDefinition $code -ReferencedAssemblies @($dll,'System.Core.dll')
$first='E:/solidwork_project/11_26_2026_motify/B_Theta90_Phi20_行程验证'
$sources=@(
    (Join-Path $base 'Paraxis_Dual5R_Coplanar_Master.SLDASM'),
    (Join-Path $base 'Paraxis_Dual5R_Coplanar_R2_Extend35.SLDASM'),
    (Join-Path $base 'Paraxis_Dual5R_Coplanar_R2_Squat38.SLDASM'),
    (Join-Path $first 'B_Phi_M20.SLDASM'),
    (Join-Path $first 'B_Phi_00_center.SLDASM'),
    (Join-Path $first 'B_Phi_P20.SLDASM')
)
function Read-SourceHash([string]$path) {
    try {
        $stream=[IO.File]::Open($path,[IO.FileMode]::Open,[IO.FileAccess]::Read,([IO.FileShare]::ReadWrite -bor [IO.FileShare]::Delete))
        $hasher=[Security.Cryptography.SHA256]::Create()
        try { $hash=[BitConverter]::ToString($hasher.ComputeHash($stream)).Replace('-','') }
        finally { $stream.Dispose(); $hasher.Dispose() }
        [pscustomobject]@{Path=$path;Hash=$hash;Error=$null}
    } catch {
        [pscustomobject]@{Path=$path;Hash=$null;Error=$_.Exception.Message}
    }
}
$before=$sources | ForEach-Object {Read-SourceHash $_}
$result=[ParaxisReadOnly]::Run([string[]]$sources)
$after=$sources | ForEach-Object {Read-SourceHash $_}
$check=$true
for($i=0;$i -lt $before.Count;$i++){ if($null -ne $before[$i].Hash -and $null -ne $after[$i].Hash){$check=$check -and $before[$i].Hash -eq $after[$i].Hash} }
$data=[ordered]@{available_source_hashes_match=$check; source_hashes_before=$before; source_hashes_after=$after; assembly_records=$result}
$data|ConvertTo-Json -Depth 20|Set-Content -LiteralPath (Join-Path $root 'P0_原装配只读回读.json') -Encoding UTF8
if(-not $check){throw 'Source hash mismatch.'}
$result | ForEach-Object { [pscustomobject]@{Assembly=[IO.Path]::GetFileName($_['path']);Count=$_['components'].Count;Pairs=$_['interference'].Count;Error=$_['error'];InterferenceError=$_['interference_api_error']} } | Format-Table -AutoSize
