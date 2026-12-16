from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET, re,hashlib,json,os
src=Path('D:/桌面/摆线关节电机——开源文件1')
deck=src/'关节电机-结构设计报告.pptx';bom=src/'关节电机-BOM.xlsx'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def parse(z,k):return ET.fromstring(z.read(k))
def text(w):return ''.join(t.text or '' for t in w.iter('{*}t')) if False else ''.join(t.text or '' for t in w.findall('.//{*}t'))
if __name__=='__main__':
 files=[deck,bom,src/'关节电机-装配体.STEP',*sorted((src/'cnc').glob('*.STEP')),Path('D:/下载/joint motor.step')]
 Path('sources.json').write_text(json.dumps({str(p):[p.stat().st_size,sha(p)] for p in files},ensure_ascii=False,indent=1),encoding='utf8')
 with ZipFile(deck) as z:
  assert z.testzip()==None
  for n in sorted(int(a[16:-4]) for a in z.namelist() if re.fullmatch('ppt/slides/slide[0-9]+.xml',a)):
   key=f'ppt/slides/slide{n}.xml';notes=f'ppt/notesSlides/notesSlide{n}.xml'
   print(n,text(parse(z,key))[:350],text(parse(z,notes))[:180] if notes in z.namelist() else '',[r.attrib['Target'].split('/')[-1] for r in parse(z,f'ppt/slides/_rels/slide{n}.xml.rels') if 'media/' in r.attrib['Target']])
 with ZipFile(bom) as z:
  assert z.testzip()==None
  strings=[text(n) for n in parse(z,'xl/sharedStrings.xml')] if 'xl/sharedStrings.xml' in z.namelist() else []
  for k in z.namelist():
   if not re.fullmatch('xl/worksheets/sheet[0-9]+.xml',k):continue
   print(k)
   for row in parse(z,k).findall('.//{*}row'):
    a=[]
    for cell in row.findall('{*}c'):
     v=cell.findtext('{*}v','');t=cell.get('t')
     a.append(strings[int(v)] if t=='s' else text(cell) if t=='inlineStr' else v)
    if any(a):print(row.get('r'),' '.join(a)[:180])
