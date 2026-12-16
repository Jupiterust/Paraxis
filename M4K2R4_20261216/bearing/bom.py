from source import *
import zipfile,xml.etree.ElementTree as et
f=next(z for z in p.glob('*.xlsx')if not z.name.startswith('~'))
raw=[]
with zipfile.ZipFile(f) as z:
 ss=[''.join(t.itertext()) for t in et.fromstring(z.read('xl/sharedStrings.xml'))]
 for n in z.namelist():
  if n.startswith('xl/worksheets/sheet') and n.endswith('xml'):
   for r in et.fromstring(z.read(n)).findall('.//{*}row'):
    x=[(ss[int(cell.findtext('{*}v'))]if cell.get('t')=='s' else cell.findtext('{*}v')) for cell in r.findall('{*}c')]
    if x and int(r.get('r'))<26:
     raw.append(dict(sheet=n,row=r.get('r'),values=json.dumps(x[:7],ensure_ascii=False)))
     print(x[:7])
rows('bom.csv',raw)

