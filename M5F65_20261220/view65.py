from physics import *
import json
p=root/'M5F64_20261220'
sets=[]
def panel(name,src,key,unit,desc,label,high=False,scale=1,limit=float('inf')):
 y=[[int(r['tick']),float(r[key])*scale,(r['axis']if key=='margin'else label),int(float(r[key])<limit)]for r in src]
 sets.append([name,unit,desc,(max if high else min)(y,key=lambda r:r[1])[0],y])
for n in [17,19]:
 a=rows(f'whole{n}.csv')
 panel('余量 '+str(n)+'∶1',a,'margin','N·m','平地回中与右足接载。每拍取十二轴最小余量。两档使用相同的 10 ms 时钟。','')
panel('重分配后',a,'pk','kPa','19 档用刚足板保持六维合量，实际压力分布仍需验证。','左足',True,1,80.00000001)
panel('右足净空',a,'gap','μm','19 档右足全板最低点。第 211 拍进入零载触地。','右足',False,1000)
panel('矩差',a,'dh','N·mm','19 档 45 组惯性与全部格力之差，限值 0.01。','质心',True,1,.01)
panel('重分配前',[r for r in rows('distribution.csv') if r['n']=='19'],'pk0','kPa','19 档 515 拍中 54 拍初始格力超过 80 kPa。','左足',True,1,80.00000001)
panel('右足接载',a,'right','N','19 档，0 到 1.5 N。传感器慢探另案，不共用这条时序。','右足',True)
for n in ['17','19']:
 a=[dict(r,margin=r['minNC'],axis=r['weak'])for r in rows(p/'drive/safe_dynamic.csv') if r['n']==n]
 panel('五窗 '+n+'∶1',a,'margin','N·m','F64 safe 五窗，归档受载静矩加刚体惯性增量。仅作筛查，未换成 39 间隔。','')
h=(p/'F64.html').read_text('utf8')
h=h[:h.index('const data=')+11]+json.dumps(sets,ensure_ascii=False,separators=(',',':'))+h[h.index(', el=id=>'):]
h=h.replace('F64','F65').replace('单足切换　·　双档受载边界','右足接载　·　双档受载复核')
h=h[:h.index('<aside>')]+"""<aside><article>平地　·　每档内拍<b>513 / 513</b><small>首尾另列，未证全程</small></article><article>17∶1　·　左 M2<b>+0.13533</b><small>局部第 200 拍　N·m</small></article><article>19∶1　·　左 N16_1<b>+0.29130</b><small>局部第 98 拍　N·m</small></article></aside>"""+h[h.index('<section>'):]
h=h.replace('三窗摘要','双档摘要').replace('independent.csv','corrected.csv').replace('接缝复查','39 间隔').replace('lift/REPORT','touch/REPORT').replace('标注五窗的三页使用独立时钟，其他页用 J 拍号。','前七页用 S079 起局部拍号，后两页用 F64 五窗拍号。').replace('[4,6].includes(k)','[4].includes(k)').replace('k===0||k>=7','k===5||k>=7')
Path('F65.html').write_text(h,encoding='utf8')
Path('test.js').write_text((p/'test.js').read_text('utf-8-sig').replace('F64','F65'),encoding='utf8')
