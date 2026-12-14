from pathlib import Path
import json,hashlib
d=Path(__file__).parent
source=d/'CAD_215320'
s=(d/'make.cs').read_text()
s=s.replace('M4D_','M4Db_').replace('Path.Combine(root,"make.cs")','Path.Combine(root,"variant.cs")').replace('Path.Combine(root,"copy.tsv")','Path.Combine(root,"variant.tsv")')
s=s.replace('Path.Combine(root,name+".tsv")','Path.Combine(root,name+".tsv")')
s=s.replace('for(int i=0;i<11;i++)Part(i);\n Check(spin==2,"ball axis");','''for(int i=0;i<2;i++){
 string tag=i==0?"B_short_pitch":"B_short_seat";
 var m=(IModelDoc2)sw.NewDocument(tpl+"Part.PRTDOT",0,0,0);
 var f=(IFeature)((IPartDoc)m).CreateFeatureFromBody3(i==0?cyl(6,-30,42):box(-32.5,.5,-29,42,-7,7),false,0);
 Check(f!=null,"ref body");f.Name=tag;
 m.Extension.get_CustomPropertyManager("").Add3("Scope",30,"Interference envelope only. Unverified support.",1);
 m.MaterialPropertyValues=new double[]{.95,.55,.15,.3,.7,.3,.3,0,0};
 Save(m,Path.Combine(path,tag+".SLDPRT"));}''')
s=s.replace('Add(d,v[0],v[1],v.Skip','Add(d,v[0]=="AA2_pitch_pin"?"B_short_pitch":v[0]=="AA2_upstream_seat"?"B_short_seat":v[0],v[1],v.Skip')
s=s.replace('sw.DocumentVisible(true,1);var files=', 'sw.DocumentVisible(true,1);var files=')
s=s.replace('int err=0;sw.ActivateDoc3(d.GetTitle(),false,1,ref err);','int err=0;sw.ActivateDoc3(d.GetTitle(),false,1,ref err);((IModelView)d.ActiveView).EnableGraphicsUpdate=false;')
s=s.replace(' d.ForceRebuild3(false);string f=Path.Combine(path,',' ((IModelView)d.ActiveView).EnableGraphicsUpdate=true;d.ForceRebuild3(false);string f=Path.Combine(path,')
(d/'variant.cs').write_text(s)
(d/'variant.ps1').write_text((d/'make.ps1').read_text().replace('make.cs','variant.cs'))
lines=[x for x in (d/'copy.tsv').read_text('utf8').splitlines() if not x.startswith(('AA2_upstream_seat.','AA2_pitch_pin.'))]
for f in sorted(source.glob('D_*.SLDPRT')):lines.append(f.name+'\t'+f.relative_to(d.parent).as_posix()+'\t'+hashlib.sha256(f.read_bytes()).hexdigest().upper())
assert len(lines)==40
(d/'variant.tsv').write_text('\n'.join(lines)+'\n',encoding='utf8')
