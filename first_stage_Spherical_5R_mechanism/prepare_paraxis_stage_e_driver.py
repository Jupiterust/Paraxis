"""Reuse the native pose driver on an isolated E5 study copy."""

from pathlib import Path

from paraxis_stage_e_native import WORK


def main():
    path=WORK/'Cad.cs'
    s=path.read_text('utf8')
    if 'SharedPose' in s:
        return
    s=s.replace('static object Pose(string task,string output,string tag,string seed){',
                'static object Pose(string task,string output,string tag,string seed,IModelDoc2 shared=null){')
    s=s.replace('if(!File.Exists(file)){\n    File.WriteAllBytes(file,Shared(copy));',
                'if(shared==null&&!File.Exists(file)){\n    File.WriteAllBytes(file,Shared(copy));')
    s=s.replace('var d=Open(file,false);','var d=shared==null?Open(file,false):shared;')
    s=s.replace('    Save(d,file);\n    d.SaveBMP',
                '''    if(shared==null)Save(d,file);
    else {
      int se=0,swarn=0;
      Need(d.Extension.SaveAs(file,0,3,null,ref se,ref swarn)&&se==0,"Save isolated pose "+tag+" "+se);
    }
    Console.Error.WriteLine(tag+" saved native");
    d.SaveBMP''')
    s=s.replace('   }finally{sw.CloseDoc(d.GetTitle());}\n }\n static object Local',
                '   }finally{if(shared==null)sw.CloseDoc(d.GetTitle());}\n }\n static object Local')
    entry='''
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
'''
    s=s[:s.rfind('}')]+entry+'}\n'
    expected=('SharedPose','shared==null?Open(file,false):shared',
              'if(shared==null)sw.CloseDoc', 'Save isolated pose')
    assert all(text in s for text in expected),[v for v in expected if v not in s]
    path.write_text(s,'utf8')


if __name__=='__main__':
    main()
