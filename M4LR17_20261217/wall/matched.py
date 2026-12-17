"""Comparable 0.40 mm projected width on J16T round bore."""
from wall17 import *
if __name__=='__main__':
    gmsh.initialize()
    gmsh.option.setNumber('General.Terminal',0)
    gmsh.option.setNumber('General.NumThreads',1)
    rows=[]
    for tail in (0,1):
        cad=shape(tail,0,3)
        for h in (.21,.14,.095):
            rows+=solve(tail,0,3,h,cad,('matched',))
    with open('matched.csv','w',encoding='utf-8-sig',newline='')as out:
        writer=csv.DictWriter(out,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    gmsh.finalize()
