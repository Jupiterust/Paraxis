from meter import *
data=j('B',P/'02_五模型八分支速度提升及对偶.json');b=j('B',P/'B_12证书与同任务见证.json');s=events();amount={}
for e in s:
 if e['stage']=='B' and e['event']=='reserve':amount[e['category']]=amount.get(e['category'],0)+e['qty']
assert len(data['models'])==8 and len(b['certs'])==12 and len(b['window_source_rows'])==413
assert amount['cert_pair']==32 and amount['query']==12 and amount['R']==24
save('B',P/'B_工作量及终检.json',dict(count=amount,models=5,raw_source='计数逐次持久预占；模型按物理方案合并，共五类八分支。物理调用、额外活动集、网扫、CAD均零。',first='K0,KI各一次SVD，选择的两个被动回代验证不含额外SVD。',conditional='六个真实被动分支均止于符号、同点未决；其内额度封存'))
