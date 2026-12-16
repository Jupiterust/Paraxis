from plate5 import *
p=next(Path('D:/桌面').glob('摆线关节电机*1'))/'关节电机-装配体.STEP'
a=list(g.walk(g.read(p),g.TopAbs_SOLID))
Path('history.txt').write_text(g.file(p)+'\n'+'\n'.join(str((i,round(g.mass(v),2),*g.box(v))) for i,v in enumerate(a)))
r=g.read('plate5.step')
for i in [62,107,127,128,129,130,131]:
 print(i,common(r,a[i]),flush=True)
