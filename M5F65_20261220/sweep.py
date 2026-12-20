from newton import *
code=(p/'continue65.py').read_text()
code=code.replace("for l in range(7,17):","for l in (16,):").replace("f'E{l:02}'","f'F{l:02}'").replace("2*a-d for a,d in zip(previous(l-1),previous(l-2))","8*a-7*d for a,d in zip(previous(9),previous(8))")
code=code.replace('if (it<2)','if (it<4)')
(p/'sweep.py').write_text(code)
(base/'sweep.ps1').write_text((base/'next.ps1').read_text().replace('continue65.py','sweep.py'))

