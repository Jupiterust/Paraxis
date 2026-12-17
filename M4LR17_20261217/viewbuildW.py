from pathlib import Path
p=Path('E:/Paraxis/M4K2R11_20261216')
s=(p/'K12R.html').read_text(encoding='utf8')
t=s[s.index('let ax=X[1]'):s.index('ctx.putImageData(im')]
d=Path('templateW.html').read_text(encoding='utf-8-sig')
Path('L17W.html').write_text(d.replace('RASTER',t).replace('(DATA)','('+Path('meshW.tmp').read_text()+')'),encoding='utf8')
a=(p/'compare.js').read_text(encoding='utf-8-sig').split("for(let k of ['s'")[0]
Path('testW.js').write_text(a.replace('compare.html','L17W.html').replace('devicePixelRatio:1','atob:s=>Buffer.from(s,"base64").toString("binary"),devicePixelRatio:1').replace('720','900').replace('460','550')+"""
for(let k of ['whole','frame','drive','side','joint','core','arm','slide','nut','cap','a','b','it']){els[k].onclick();cb();console.log(k,im.data.length,els.mass.textContent);fs.writeFileSync('W17'+k+'.rgba',im.data)}""")
Path('png.js').write_text((p/'render.js').read_text().replace('1080,h=690','1260,h=770'))




