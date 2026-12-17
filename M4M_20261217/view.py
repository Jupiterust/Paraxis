from massM import *
import base64
d=Path('E:/Paraxis/M4K2R11_20261216')
s=(d/'K12R.html').read_text(encoding='utf8')
raster=s[s.index('let ax=X[1]'):s.index('ctx.putImageData(im')]
tok=lambda a:base64.b64encode(a.tobytes()).decode()
data={}
for k,z in dict(np.load('meshes.npz')).items():
 v,j=np.unique(np.rint(z*1000).astype('<i4'),axis=0,return_inverse=True)
 data[k]=[tok(v),tok(j.astype('<u4'))]
tags={}
for i,g in enumerate(['frame frame_head tray','battery loom electronics','shell encoder ties output_head front new_flange backplate','arms hinges','OC_OD OC_insert','CP09 DP05','PE07','N16 ankle F3S','plate','wheel','W0']):
 for x in g.split():tags[x]=i
parts=[[k,k[1:]if k[1:4]=='low'else k,11 if k.endswith('low110')else 12 if k.endswith('low089')else 9 if k.endswith('low105')else tags[r['category']]]for k,r in b.items()]
maps={}
for key,y in poses.items():
 dct={k:np.array(v) for k,v in y['T'].items()}
 for i in [18,105,110,89]:
  k='Llow%03d'%i;dct['local'+k]=np.linalg.inv(dct['Llow110'])@dct[k]
 maps[key]={k:v[:3].round(9).flatten().tolist()for k,v in dct.items()}
s=Path('screen.html').read_text(encoding='utf-8-sig').replace('RASTER',raster)
for k,v in zip(('DATASET','SCENES','PARTS'),(data,maps,parts)):s=s.replace(k,json.dumps(v,separators=(',',':')))
Path('M01.html').write_text(s,encoding='utf8')
a=(d/'compare.js').read_text(encoding='utf-8-sig').split("for(let k of ['s'")[0].replace("compare.html","M01.html").replace('devicePixelRatio:1','atob:s=>Buffer.from(s,"base64").toString("binary"),devicePixelRatio:1').replace('720','560').replace('460','510')
Path('check.js').write_text(a+"""
let target=Buffer.alloc(3*840*765*4);
for(let [j,k] of ['all','Wheel_450','Q1_K012','tire','cap','foot'].entries()){
if(k.includes('_')){els.pose.value=k;els.pose.onchange()}else els[k].onclick();cb()
let frame=Buffer.from(im.data);console.log(k,els.title.textContent,frame.filter((x,i)=>i%4===3&&x>0).length)
if(j<3)for(let i=0;i<765;i++)frame.copy(target,(i*3+j)*840*4,i*840*4,(i+1)*840*4)}
fs.writeFileSync('result.rgba',target)""")
Path('png.js').write_text((d/'render.js').read_text().replace('1080,h=690','2520,h=765'))

