from physics import *
p=base/'center'
s=(p/'feedback.py').read_text('utf-8-sig').replace('for j in order:',"""order=[j for j in range(515) if not (project/f'V{mode[1:]}/{j}.npz').exists()]
for j in order[batch::batches]:""")
(p/'supplement.py').write_text(s)
for n in (17,19):
 (p/f'X{n}_input.npz').write_bytes((p/f'V{n}_input.npz').read_bytes())
(base/'supplement.ps1').write_text((base/'solve.ps1').read_text('utf-8-sig').replace('/joint','/center').replace('run.py','supplement.py'))

