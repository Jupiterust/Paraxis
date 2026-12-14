from pathlib import Path
import hashlib
d=Path(__file__).resolve().parent
s=(d/'make.cs').read_text()
assert (d/'CAD_223217/source.cs').read_bytes()==(d/'make.cs').read_bytes()
for line in s.splitlines():
 if 'rod(' not in line or 'h=' not in line or 'true)' not in line:continue
 a=line.split('rod(')[1].split(')')[0];q=a.split(',')
 if len(q)!=8:continue
 if q[2].startswith('237.'):q[2]=str(float(q[2])-11)
 if q[2].startswith('411.'):q[2]=str(float(q[2])+11)
 if q[2].startswith('262.'):q[2]=str(float(q[2])-11);q[-1]='174'
 s=s.replace(line,line.replace(a,','.join(q)))
s=s.replace('var h=box(-150,30,-50,50,-50,-42);','''var h=box(-150,30,-50,50,-50,-42);
 foreach(double x in new[]{-148.5,-106.5,-64.5})foreach(double y in new[]{-48.5,1.0})
 h=op(h,box(x,x+40,y,y+47.5,-48.6,-40));
 h=op(h,box(22.5,28.5,-48.5,48.5,-48.6,-40));
 foreach(int i in new[]{-1,1}){
 double y=i*14;
 h=op(h,box(-22,22,y-3.8,y+3.8,-48.6,-40));
 double u=i*44;
 h=op(h,box(-22,22,u-4.5,u+4.5,-48.6,-40));}
 ''').replace('double a=13.5*k-2.5,b=a+5;','double a=16*k-5,b=a+10;').replace('box(a,b,-6,6,-43,14)','box(a,b,-8,8,-43,14)').replace('X(6.8,a,b)','X(8,a,b)').replace('X(4,-18,18)','X(4,-23,23)').replace('X(4,-16,16)','X(4,-21,21)')
s=s.replace('return op(h,ring(5,3.55,6.9,7.8));','''h=op(h,ring(5,3.55,6.9,7.8));
 return op(h,ring(5,3.55,15.1,16));''').replace('case "E_lock":','''case "E_washer":return ring(6,4,7.75,8.95);
 case "E_retain":return op(ring(5.6,3.6,15.15,15.95),box(0,7,-2.9,2.9,15,17));
 case "E_lock":''').replace('"E_lock","E_pitch"','"E_lock","E_retain","E_washer","E_pitch"').replace('"E_lock","E_bolt"','"E_lock","E_retain","E_washer","E_bolt"')
s=s.replace('M4E_','M4Er_').replace('make.cs','improved.cs').replace('nodes.Length==77','nodes.Length==81').replace('name+".tsv"','"r_"+name+".tsv"')
# Unique part names prevent same-name resolution across the alternatives.
s=s.replace('tag+".SLDPRT"','"R_"+tag+".SLDPRT"').replace('Add(d,v[0],','Add(d,(v[0].StartsWith("E_")?"R_":"")+v[0],')
(d/'improved.cs').write_text(s)
(d/'improved.ps1').write_text((d/'make.ps1').read_text().replace('make.cs','improved.cs'))
for key in ['F0_L','F0_R','S1_L','S1_R']:
 rows=[]
 for r in (d/(key+'.tsv')).read_text().splitlines():
  rows.append(r)
  if r.startswith('E_lock\t'):
   for end in ['retain','washer']:rows.append(r.replace('lock',end))
 assert len(rows)==81
 (d/('r_'+key+'.tsv')).write_text('\n'.join(rows)+'\n')
