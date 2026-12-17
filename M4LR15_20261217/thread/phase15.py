from flank15 import *
fine=[]
with open('solve.csv') as f: rows=list(csv.DictReader(f))
for ID in 'ABC':
    for edge in [0,1]:
        g=shape(ID,edge)
        x=max((a for a in rows if a['ID']==ID and int(a['edge'])==edge and a['P0']=='2000'),key=lambda a:float(a['peak']))
        m=mesh(g,nt=288,nr=6)
        for deg in range(0,360,2):
            fine.append(dict(ID=ID,edge=edge,row=x['row'],P=x['P'],M=x['M'],**solve(g,m,float(x['P']),float(x['M']),deg)))
        print(ID,edge,max(fine[-180:],key=lambda a:a['peak']))
out('fine',fine)
