"""Hash-pinned JP record. No keys or active authorization in this package."""
from pathlib import Path
import csv,sys,os,json,winreg,ctypes as c,subprocess
from protocol import demand,sha,enc,store,clock
import winwatch
ROOT=Path(__file__).resolve().parent
DOC=ROOT.parent
TASK=DOC/'19_首批正式执行任务书_V1.3.md'
NORM=DOC/'20_规范附件指纹.csv'
PROG=DOC/'04_program.json'
N=10**9
POLICY=dict(project='Paraxis-Supervisor-E01-v323',edition='1.3',phases=['E0','E1'],
 units={'P01':[1,1,0,31,192,36],'P02':[1,1,1,31,193,40]},trees=2,
 seconds=[2450,240,120,120,44],lead=7,repeat=False,stop='first_failure_or_P02',
 forbid=['robot','real_data','E2-E7','recovery','debug','injection','retry','alternative'])
def read(path):return json.loads(path.read_bytes())
def digest(path):return sha(path.read_bytes())
def strict(raw):
 def reject(value):raise ValueError('invalid JSON number: '+value)
 def distinct(items):
  obj={}
  for key,value in items:
   if key in obj:raise ValueError('duplicate JSON key: '+key)
   obj[key]=value
  return obj
 return json.loads(raw.decode('utf-8'),object_pairs_hook=distinct,parse_constant=reject,parse_float=reject)
def grant(pin):
 demand(len(pin)==64 and bytes.fromhex(pin).hex()==pin,'external pin')
 auth=DOC/'JP_AUTH'
 raw=(auth/'record.json').read_bytes()
 demand(sha(raw)==pin,'JP out-of-band hash')
 g=strict(raw)
 expect=dict(policy=POLICY,JP=digest(auth/'JP.txt'),review=digest(auth/'A1.txt'),
    task=digest(TASK),norm=digest(NORM),programs=digest(PROG),decision='JP_AUTHORIZE_E0_E1_ONCE')
 demand(g==expect and enc(g)==enc(expect),'authority')
 for file in ['JP.txt','A1.txt']:
  text=(auth/file).read_text(encoding='utf-8-sig').lower()
  demand(all(g[n] in text for n in ['task','norm','programs']),'reference')
  demand(('jp_authorize_e0_e1_once' if file=='JP.txt' else 'a1_review_pass_e0_e1') in text,'decision')
 return g
def verify_sources():
 with NORM.open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
 seen=set()
 for row in rows:
  p=(DOC/row['path']).resolve()
  demand(p.is_relative_to(DOC) and p not in seen,'norm paths')
  seen.add(p)
  demand(digest(p)==row['sha256'] and p.stat().st_size==int(row['bytes']),'norm '+p.name)
 files=read(PROG)
 demand(PROG in seen and {x.relative_to(ROOT).as_posix() for x in ROOT.rglob('*') if x.is_file()}==set(files),'program set')
 for n,h in files.items():demand((ROOT/n).resolve() in seen and digest(ROOT/n)==h,'program '+n)
 for n in ['08_environment.json','08_dependencies.json','09_events.json','10_events.json']:
  demand(DOC/n in seen,'missing normative item')
 return files
def environment(full):
 e=read(DOC/'08_environment.json')
 demand(str(ROOT)==e['code'] and sys.executable==e['exe'] and sys.version==e['version'] and
        digest(Path(sys.executable))==e['python_sha'] and c.sizeof(c.c_void_p)==8,'runtime')
 demand(sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode and sys.flags.utf8_mode and __debug__,'flags')
 demand(sys.getwindowsversion().build==e['os_build'],'build')
 with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r'SOFTWARE\Microsoft\Windows NT\CurrentVersion') as reg:
  demand(winreg.QueryValueEx(reg,'UBR')[0]==e['ubr'],'revision')
 demand(set(os.environ)==set(k.upper() for k in e['env']) and all(os.environ[k]==v for k,v in e['env'].items()),'environment')
 for drive,vol in e['volumes'].items():
  buf=c.create_unicode_buffer(128)
  demand(c.windll.kernel32.GetVolumeNameForVolumeMountPointW(drive+':\\',buf,len(buf)) and
         buf.value.casefold()=='\\\\?\\volume{'+vol+'}\\','volume')
 deps=read(DOC/'08_dependencies.json')
 if full:
  for n,h in deps.items():demand(digest(Path(n))==h,'runtime dep '+n)
 return dict(domain=winwatch.domain(),runtime=e,loaded=loaded())
def loaded():
 deps=read(DOC/'08_dependencies.json');files=read(PROG)
 allow={Path(p).resolve():h for p,h in deps.items()}
 allow.update({(ROOT/n).resolve():h for n,h in files.items()})
 found={}
 for m in tuple(sys.modules.values()):
  p=getattr(m,'__file__',None)
  if p and not p.startswith('<'):
   path=Path(p).resolve()
   if path not in found:
    demand(path in allow and digest(path)==allow[path],'module '+p)
    found[path]=allow[path]
 return {str(k):v for k,v in found.items()}
def paths():
 e=read(DOC/'08_environment.json')
 return Path(e['primary']),Path(e['backup'])
def pair(name,data):
 # A torn or single-sided record is a consumed/unknown fact, never reusable.
 for root in paths():store(root/name,enc(data))
def both(name):
 p,q=paths();b=(p/name).read_bytes()
 demand(b==(q/name).read_bytes(),'split evidence')
 return strict(b)
def child_command():
 return [sys.executable,'-I','-S','-B','-c',
 'import sys,time;sys.stdout.buffer.write(b"READY");sys.stdout.buffer.flush();sys.exit(0) if sys.stdin.buffer.read(1)==b"Q" else time.sleep(240)']
def make_spec(slot,anchor,pin):
 demand(slot in POLICY['units'],'slot')
 e0=both('E0.json');t=e0['origin'];phase=both('E0.confirm')['E1start']
 demand(e0['pin']==pin and t<=phase<t+120*N and phase<=anchor,'timeline')
 if slot=='P02':
  gate=both('P01.release')
  demand(not any((path/name).exists() for path in paths() for name in ('failed.json','P01.exception')),'blocked prefix')
  demand(gate['pin']==pin and gate['checked']<=anchor and gate['slot']=='P01' and
         all(digest(path/name)==h for path in paths() for name,h in gate['hashes'].items()),'P01 release')
  first=both('P01.close')
  demand(first['verdict']=='PASS' and first['finished']<=anchor and first['pin']==pin,'P01 sealed')
 root,backup=paths();env=read(DOC/'08_environment.json');files=read(PROG)
 names=['protocol.py','ports.py','payload.py','jobguard.py','worker.py','supervisor.py',
        'empty/geometry_ops.py','empty/legacy_terms.py','empty/proof.py']
 cap=POLICY['units'][slot][-1]*N
 return dict(run=pin,slot=slot,mode='EMPTY',key='EMPTY/E01/'+slot,version='3.2.3',program=files['supervisor.py'],
  files={k:files[k] for k in names},runtime=env['version'],python=env['python_sha'],argv=child_command(),
  child='normal' if slot=='P02' else 'none',folder=str(root/slot/'inner'),emergency=str(backup),
  capture=str(root/slot/'profile.jsonl'),unit_start=anchor,unit_cap_ns=cap,total=t+2450*N,batch=t+240*N,
  phase=phase+120*N,parent_deadline=phase+120*N,guard=7*N,
  chain_tail=sha(enc(e0 if slot=='P01' else both('P01.release'))))
def deadline(s):return min(s['total'],s['batch'],s['phase'],s['parent_deadline'],s['unit_start']+s['unit_cap_ns'])
def approve(spec):
 g=grant(spec['run']);verify_sources()
 demand(both('authority.json')['grant']==g and both('E0.json')['domain']==winwatch.domain(),'authority context')
 return enc(spec)==enc(make_spec(spec['slot'],spec['unit_start'],spec['run'])) and clock()<deadline(spec)-spec['guard']
def claim(ident,spec_sha,D):
 # Outer has already consumed the root. Boss can redeem its one use only.
 slot=ident['slot'];r=both(slot+'.root');s=r['spec']
 demand(r['pid']==os.getppid() and r['D']==D==deadline(s) and r['spec_sha']==spec_sha==sha(enc(s))
        and ident=={k:s[k] for k in ('slot','run','key','version','mode','program')},'claim identity')
 demand(clock()<D-s['guard'],'late claim')
 pair(slot+'.redeemed',dict(pid=os.getpid(),parent=os.getppid(),sha=spec_sha,at=clock()))
 return clock()<D-s['guard']
