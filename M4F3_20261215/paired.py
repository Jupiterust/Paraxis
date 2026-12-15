from pathlib import Path
d=Path(__file__).resolve().parent
r=d/'R';s=d/'S';s.mkdir()
for f in list(r.glob('*.tsv'))+[r/'geometry.json',r/'J_inputs.json']:(s/f.name).write_bytes(f.read_bytes())
a=(r/'make.cs').read_text().replace('M4F3R','M4F3S').replace('"I_"','"K_"')
# Recess 0.12; gap across flats 0.018. Increase thrust spacer by 0.08 mm.
for x,y in [('6.012,4.561','6.012,4.559'),('6.95,5.9,17','6.95,5.78,17'),('6.6,4.56,6.91,8.91','6.6,4.56,6.88,8.96')]:
 assert x in a
 a=a.replace(x,y)
(s/'make.cs').write_text(a)
(s/'make.ps1').write_text((r/'make.ps1').read_text().replace('M4F3R]','M4F3S]').replace(str(r),str(s)))

