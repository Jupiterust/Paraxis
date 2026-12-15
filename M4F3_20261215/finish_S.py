from pathlib import Path
d=Path(__file__).resolve().parent
r=d/'R';s=d/'S'
for n in ['audit.py','view.py','screen.py','sole.py']:
 a=(r/n).read_text('utf8').replace('I_','K_').replace('CAD_105507','CAD_110239').replace('F3R','F3S').replace('4.56**2)*.00785','4.56**2)*.00785').replace("g['E_washer']/2-2*pi","g['E_washer']/2-2.08*pi").replace("0.323°","0.264°").replace("端盖压在轴端","壳底让位 0.12 mm")
 (s/n).write_text(a,'utf8')
a=(d/'stack.py').read_text('utf8').replace("!='F3R'","!='F3R'").replace("d/'temperature.csv'","d.parent/'temperature.csv'").replace('10.1*h','10.22*h').replace('8.86*s','8.94*s').replace('2.2*h-2*s','2.2*h-2.08*s').replace('cap_lead_with_075_relief=cap-bottom+.075*h','cap_lead_50um_error=cap-bottom-.05').replace('8.86s','8.94s').replace('2.2h-2s','2.2h-2.08s')
(s/'stack.py').write_text(a,'utf8')


