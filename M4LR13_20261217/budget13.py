from joint12 import *
s=p.parent/'M4LR12_20261217'
vals=lambda k:{t['id']:float(t['V'])*.00785 for t in table(k)}
prev={t['name']:float(t['net'])for t in table(s/'budget')}
old=vals(s/'L12S_E0')
fe=vals('frame/retain')
frame=sum(fe[i]-old[i]for i in fe)
r=[]
for k in ['L08P+R5','L08P+R5+J12G','L12S+G','B','C']:
 if len(k)>1:m=prev[k];tag=k
 else:
  trial=vals('L13'+k+'_E0');assert old.keys()==trial.keys()
  mods=vals('changes'+(''if k=='B'else 'C'))
  dm=sum(mods[i]-old[i]for i in mods)
  assert abs(dm+frame-sum(trial[i]-old[i]for i in trial))<1e-6
  print(k,dm,frame)
  for tag,m in [('L08P+R5+J13'+k,prev['L08P+R5+J12S']+dm),('L13'+k,prev['L12S']+dm+frame)]:
   r.append(dict(name=tag,net=m,vsWorking=m-prev['L08P+R5'],**{f'm{i}':651.4067310517646-m-4*(i-210)for i in [210,220,230,250]}))
  continue
 r.append(dict(name=tag,net=m,vsWorking=m-prev['L08P+R5'],**{f'm{i}':651.4067310517646-m-4*(i-210)for i in [210,220,230,250]}))
write('budget',r)

