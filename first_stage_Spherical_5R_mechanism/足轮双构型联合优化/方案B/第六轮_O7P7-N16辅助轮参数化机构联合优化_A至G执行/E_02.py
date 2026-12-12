from meter import *
d=j('E',P/'E_screen.json')
for t,y in d.items():
 print(t,[(x['id'],x['F'].get('metrics'),x['static'].get('loads')) for x in y['points']]); print({k:(i['status'],i.get('objective')) for k,i in y['supplements'].items()})
