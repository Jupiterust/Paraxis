from pathlib import Path
d=Path(__file__).resolve().parent
r=d/'R'
def read(n):return (d/n).read_text('utf8')
def write(n,s):(r/n).write_text(s,'utf8')
s=read('audit.py').replace("('F3',d,d/'CAD_104850','H_',79)","('F3R',d,d/'CAD_105507','I_',79)").replace("if key=='F3':","if key=='F3R':").replace('26.14','26.24').replace('10.5)','10.6)').replace('8.1+6.7**2*2','6+6.1**2*1.7').replace('1.3*.95','1.3*.75').replace('6.8**2-4.56','6.6**2-4.56').replace('d.parent/','d.parent.parent/')
write('audit.py',s)
write('screen.py',read('screen.py').replace('H_E_', 'I_E_').replace("n='H_'+n","n='I_'+n"))
write('sole.py',read('sole.py').replace("d.parent/'M4E","d.parent.parent/'M4E").replace("CAD_104850/H_","CAD_105507/I_"))
s=read('view.py').replace('d.parent/','d.parent.parent/').replace("d/'CAD_104850'","d/'CAD_105507'").replace('("G_","H_")','("G_","I_")').replace('F3.html','F3R.html').replace('F3　','F3R　').replace('F3 版','F3R 版').replace('M4-F3','M4-F3R').replace("[5:-7]","[-11:-7]").replace('双平面传扭，双钉支座，外端限位盖。','双平面传扭，端盖压在轴端。名义换向空程 0.323°。').replace('轴、限位件与垫圈','输出轴与垫圈').replace('机壳、支承与螺钉','机壳与桥架').replace('轮组与 CPE\']','轮组与 CPE\',\'双面支座与螺钉\',\'外端限位件\']').replace("'80959b']","'80959b','ba5b30','6a96ac']").replace('i<10;i++','i<labels.length;i++').replace('i=0 if n in','i=11 if a_id=="E_retain" else 10 if a_id in ("E_support","E_bolt") else 0 if n in').replace('[7,8,9]','[7,8,9,10,11]').replace('[-158,-69,253]','[-159,-70,254]').replace('w/115,h/87','w/92,h/76').replace("?.78:.48","?.78:.78")
write('view.py',s)
