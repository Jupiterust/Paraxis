from form import *
B=Path('E:/Paraxis/M4LR2_20261216')
def strong(j,b):return int(j)==3 or (int(j)==2 and b==170)
if __name__=='__main__':
 for j in [2,3]:
  seat=get(B/(('C' if j==2 else 'H')+'seat%d.step'%j))[0]
  y=mid('L'+str(j))
  for b in angles:
   if strong(j,b):
    for z in [-17,15.35]:seat=g.cut(seat,box(b,62.5,y-7,z,22,14,1.65))
  save('Dseat'+str(j),[simple(seat)])
 s=(B/'flex.py').read_text(encoding='utf-8-sig').replace('for x in u:',"for bi,x in enumerate(u):\n   rr=14.25 if (j==3 or bi==1) else 14.65").replace('sign*14.65','sign*rr').replace('1.51','rr-13.14').replace('g.mesh.generate(3)',"gmsh.option.setNumber('Mesh.Algorithm',5)\n g.mesh.generate(3)").replace('for j in range(1,5):','for j in [2,3]:')
 Path('stiff.py').write_text(s)
