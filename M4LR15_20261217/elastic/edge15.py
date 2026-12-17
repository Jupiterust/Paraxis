from elastic15 import *
# Check signed outermost cap pressure for challenge columns
sel=[r for r in read("elastic.csv") if r["P0"]=="2500" and float(r["settle"])==.005]
out=[]
for mod in (210000,110000,75000):
 for N in (3,2):
    group=[r for r in sel if int(r['Et'])==mod and int(r['N'])==N]
    def signed(r):
        if float(r['capOpen'])>0:return -1e3*float(r['capOpen'])
        return (2*float(r['P'])/area-float(r['pCap']))/50.
    worst=min(group,key=signed)
    c,F=next((c,F) for c,F in cases() if c['key']==worst['key'] and c['tag']==worst['tag'])
    for n,nr,nt,ng in [(48,6,144,24),(192,16,576,192)]:
        r=worst if n==48 else {**c,**calc(c['key'],F,2500,mod,.005,N,n,nr,nt,ng=ng)}
        out.append({**r,"capSigned_um":signed(r)})
        print(mod,N,c['tag'],c['key'],n,signed(r),r['line'])
write('edge',out)
