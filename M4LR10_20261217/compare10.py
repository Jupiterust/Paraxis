from pathlib import Path
import csv,numpy as np,json
def read(k):return list(csv.DictReader(open(k+'.csv',encoding='utf-8-sig')))
src=Path('E:/Paraxis/M4LR9_20261217')
a=np.load('RS.npz')
j=np.where((a['ix']==720)&(a['flip']==1))[0].item()
w=a['w'][4,:,j]
panels=[]
for root,s in [(src,'Q'),(Path('.'),'R')]:
 f=np.load(root/'arm'/('fine'+s+'C2_2.4.npz'))
 m=f['M']@w
 m[:,:3]-=m[:,:3].mean(1,keepdims=True)
 y=np.sqrt(1.5*((m[:,:3]**2).sum(1)+2*(m[:,3:]**2).sum(1)))
 C=f['C'];hot=C[y.argmax()]
 assert abs(max(y)-next(float(r['peak'])for r in read('arm/stress10') if r['tag']=='RS' and r['model']=='fine'+s+'C2_2.4'))<1e-6
 panels.append([[round(float(C[i,0]),3),round(float(C[i,1]),3),round(float(y[i]),3)]for i in np.argsort(y)if 5<C[i,1]<39 and 55<C[i,0]<100])
data=[]
r=read('frame/cycle')
for g in [0,.07,.08]:
 data.append([[sum(int(t['four'])for t in r if float(t['opening'])==g and int(t['delta'])==i),max(float(t['drop'])for t in r if float(t['opening'])==g and int(t['delta'])==i)]for i in range(-60,11)])
Path('compare.html').write_text(Path('compare.tpl').read_text(encoding='utf-8-sig').replace('SERIES',json.dumps([panels,data],separators=(',',':'))),encoding='utf-8')
