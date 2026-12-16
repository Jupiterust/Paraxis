from load import *
records=[];err=[]
for k in ('focus','rays'):
 b=(out.parent/(k+'.csv')).read_bytes();sources['../'+k+'.csv']=hashlib.sha256(b).hexdigest().upper()
 for i,r in enumerate(rows(b)):
  if r['free']!='True':continue
  for j,ch in enumerate('CD'):
   v=out1[2*int(float(r['index']))+j];z=float(r['Pn'])
   N=v['N0']+z*v['N_z'];A=v['axial'];V=v['tangent'];L=v['L'];M=v['M_O_j']
   diff=abs(v['B0']+v['B_z']*z-float(r[ch+'_Bb']))
   assert diff<1e-6 and abs(N-float(r[ch+'n']))<1e-6
   err.append(diff)
   if k!='rays':continue
   for tag in ['mesh','S16','S24','S32']:
    if tag=='mesh':
     top,low=[x for x in ins if x['side']==r['side'] and x['X']=='O'+ch]
     a,c=[(y['from_O']+y['to_O'])/2 for y in (low,top)]
     l1,l2=low['width'],top['width'];dia=6
    else:
     s0=int(tag[1:]);a=80.46243-s0/2;c=a+s0
     l1=l2=6;dia=12
    s=c-a;w=(a+c)/2;my=M-w*N;mn=-(L-w)*V
    U=np.array([V,N]);Vout=U/2+np.array([-mn,my])/s;Vin=U-Vout
    assert abs(Vin[0]*a+Vout[0]*c-L*V)<1e-6 and abs(Vin[1]*a+Vout[1]*c-M)<1e-6
    f1,f2=map(np.linalg.norm,[Vin,Vout]);mb=math.hypot(M-c*N,(L-c)*V)
    sig=32*mb/math.pi/dia**3+4*abs(A)/math.pi/dia**2
    records.append(dict(row=i,idx=v['i'],side=v['side'],arm=ch,tag=tag,at=w,span=s,A=A,radial=math.hypot(V,N),moment=math.hypot(my,mn),force1=f1,force2=f2,Rpeak=max(f1,f2),p1=f1/(dia*l1),p2=f2/(dia*l2),p_peak=max(f1/(dia*l1),f2/(dia*l2)),dia=dia,Mouter=mb,sigma=sig))
print(len(err),max(err))
save('recheck.csv',records)
for ch in 'CD':
 for k in ['mesh','S16','S24','S32']:
  for l in [48,88]:
   print(ch,k,l,[(h,max((round(float(abs(r[h])),2),r['row']) for r in records if r['arm']==ch and r['tag']==k and r['idx']<l)) for h in ['A','radial','moment','Rpeak','p_peak','sigma']])
(out/'check_inputs.json').write_text(json.dumps(sources,indent=2,ensure_ascii=False),encoding='utf-8')
