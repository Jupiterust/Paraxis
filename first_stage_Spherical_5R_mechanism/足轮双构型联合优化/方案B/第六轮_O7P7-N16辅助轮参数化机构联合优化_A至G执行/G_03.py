from meter import *
m=j('G',P/'signed.json');v=j('G',Path(m['A_450端点原键重建.json']));print([(k,str(x)[:170]) for k,x in v['complete']['support'][0].items()]);print('groups',str(v['complete']['group'])[:650]);q=Path(m['C_同点原始向量.npz']).parent;fs=txt('G',q/'CD_两结果六维扳手.csv');print(fs.splitlines()[:2]);d=j('G',P/'G_endpoint.json')
for typ,s in d.items():
 x=s['checks']['F'];print(typ,x['passive_rates'],x['WM_rates'],x['axes12_rad_per_mm'],max(abs(z) for z in x['contact_velocity']))

