from pathlib import Path
import hashlib,json
d=Path(__file__).parent
f=d.parent/'M4F_20261214'
H={v:k for k,v in [r.split('  ',1) for r in (f/'SHA256.txt').read_text().splitlines()]}
for n,h in H.items():assert hashlib.sha256((f/n).read_bytes()).hexdigest().upper()==h,n
assert (f/'make.cs').read_bytes()==(f/'CAD_225809/source.cs').read_bytes()
def read(n):return (f/n).read_text(encoding='utf-8-sig')
for n in ['geometry.json','copy.tsv','J_inputs.json']:(d/n).write_bytes((f/n).read_bytes())
for pose in ['F0_L','S1_L','F0_R','S1_R']:
 n='r_'+pose+'.tsv'
 rows=[r for r in read(n).splitlines() if not r.startswith('E_lock\t')]
 assert len(rows)==75
 (d/n).write_text('\n'.join(rows)+'\n')
s='\n'.join(r for r in read('make.cs').splitlines() if r.strip())
s=s.replace('M4F','M4F2').replace('"F_"','"G_"').replace('nodes.Length==77','nodes.Length==75').replace('"E_lock",','')
s=s[:s.index(' h=op(h,cyl(3.9,6.8')]+'''
 h=op(h,cyl(5.35,6.8,7.75),true);
 h=op(h,cyl(4.5,7.75,33),true);
 h=op(h,ring(5,4.2,15.1,16));
 return op(h,cyl(2.2,-11,34));}
 case "E_washer":return ring(6.4,4.60,7.75,8.96);
 case "E_retain":return op(ring(6,4.23,15.12,15.98),box(0,7,-3.4,3.4,15,17));
 '''+s[s.index('case "E_case":'):]
s=s.replace('foreach(int j in new[]{25,43})h=op(h,rod(-17,0,j+3,1,0,0,1.65,8));','''foreach(int j in new[]{25,43}){
 h=op(h,rod(-17,0,j+3,1,0,0,1.65,8));
 foreach(int k in new[]{-1,1}){
 double c=k*6.52;
 h=op(h,box(-16,-6.5,c-1.5,c+1.5,j-2,j+6),true);
 h=op(h,box(-16,-11,k>0?4.5:-7,k>0?7:-4.5,j-2,j+6),true);
 }}''')
# join the side walls through overlapping roots before adding the cheeks
a='h=op(h,box(-16,-6.5,c-1.5,c+1.5,j-2,j+6),true);'
b='h=op(h,box(-16,-11,k>0?4.5:-7,k>0?7:-4.5,j-2,j+6),true);'
s=s.replace(a+'\n '+b,b+'\n '+a)
s=s.replace('cyl(3.93,-1,7)','cyl(4.53,-1,7)')
s=s.replace('Log("item",new{stage,id,','string library="";var material=((IPartDoc)doc).GetMaterialPropertyName2("",out library);Log("item",new{stage,id,material,')
(d/'make.cs').write_text(s)
(d/'make.ps1').write_text(read('make.ps1').replace('M4F_20261214',d.name).replace('[M4F]','[M4F2]'))
print('prior records checked',len(H))

