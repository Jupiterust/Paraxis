from run19 import *
out=[]
for pars in [('edge102',2550,1.20,1.02),('edge090',2550,1.2,.9)]:
 part=[run(c,F,pars,clock,az)for (c,F),clock,az in product(cat,range(0,360,60),range(0,360,45))]
 out.extend(part)
 print(pars[0],min(t['P']for t in part),min(t['ret']for t in part),max(t['gap']for t in part),flush=True)
write('edge',out);write('edgeInit',init);write('edgeRest',rest)
