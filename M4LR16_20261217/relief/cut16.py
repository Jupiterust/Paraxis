"""Axial tool-section challenge. mm, no machine performance presumed."""
from pathlib import Path
import csv,math
q=1/math.sqrt(3);p=.50
def put(k,r):
 with open(k+'.csv','w',encoding='utf-8-sig',newline='')as stream:
  w=csv.DictWriter(stream,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
 print(k,len(r))
p15=Path('E:/Paraxis/M4LR15_20261217')
def read(k):
 with open(p15/'thread'/(k+'.csv'),encoding='utf-8-sig')as f:return list(csv.DictReader(f))
E=read('equivalent')
flanks=[];out=[];body=[]
for d in [10.32,10.34,10.40]:
 r=d/2-.005
 G=2.35-.01;b=2.05+.01
 R=5.51;Y=p/16+q*(R-r)
 bare=G-b-Y
 # Axial uncertainty ±.010 plus .010 axial cutter allowance, .020 lag
 for slope in [1,1.4,1.5,1.6,1.7,1.75,2,3]:
  D=R-r
  lim=max(q*D,D/slope)+p/16
  M=G-b-lim-.010-.010-.020
  worst=max(z+p/16+q*(D-slope*z) for z in (j*D/slope/500 for j in range(501)))
  assert abs(worst-lim)<1e-10
  out.append(dict(bore=d,slope=slope,guideRmin=r,idealFlank=Y,idealMargin=bare,
    worstBladeHalf=lim,lagMax=G-b-lim-.02,trialMargin=M,minSlope=D/(G-b-.04-p/16),
    turnsToClear=(D+.02)/slope/p,plungeDeficit=.28-Y-(p/16+q*(R-(5.50-5*math.sqrt(3)*p/16)))))
 for nose in [.01,.02,.04,.06]:
  for stand in [.38,.50,.70]:
   # DIN/ISO system not assumed, shank trial Ø6 and axial section jaw.
   roll=nose/math.sqrt(3)
   rootClear=5.50-5.49-nose/2
   body.append(dict(bore=d,nose=nose,stickout=stand,
    tipFlat=p/8-2*roll,radialBlend=nose/2,worstFlankClear=rootClear,
    bodyBack=r-.02-(R-stand),oppositeAtRetract=r-.02-(6-(r-.02-stand)),
    radialLip=5.575-.03-R,grooverSlack=.28-.16-2*.03-2*.010,
    grooverFront=5.50-5*math.sqrt(3)*p/16-.02-(5.585-stand)))
 for t in E:
  # all nominal or correlated edge variants, augmented by fixed upper bound Y for cylindrical reach.
  n=lambda k:float(t[k])
  l,h=n('l'),n('h')
  U=min(h,G-Y-p/4-n('d')-.04)
  L=max(l,n('X')-n('s')+p/4+.04)
  assert U==h and L==l
  flanks.append(dict(bore=d,edge=t['edge'],raw=(n('k')-n('j'))/p,paired=(h-l)/p,
    insideMargin=G-Y-p/4-n('d')-.04-h,outsideMargin=l-(n('X')-n('s')+p/4+.04),
    lastRequired=h+p/4+n('d'),length=U-L,turns=(U-L)/p,
    projectedArea=math.pi*(n('R')**2-n('r')**2)*(U-L)/p))
put('exit',out);put('body',body);put('flanks',flanks)
skin=[]
for x in [3.4,3.45,3.455,3.5,3.55,3.6]:
 for G in [2.30,2.35]:
  b=x-.82-G-.025;t=5-x-1.26-.025
  skin.append(dict(groove=G,pin=x,nomGroove=x-.82-G,nomBossTail=5-x-1.26,
    grooveWorst=b,bossTail=t,outerPocket=5-x-.95-.025,crossTail=5-x-.82-.025,
    headTailProjection=5-x-1.24-.025,shaftTail=5.35-x-.815-.025,
    shaftLead=x-.815-2.05-.025,nearFlat=x-1.26-1.6-.025,
    bossRim=1.26-.95-.005-.005-.010,
    pocketAxisGap=x-.95-G-.025,minPair=min(b,t),
    jointOpt=(5-1.26+.82+G)/2))
put('edge',skin)
for a in out:
 if a['slope']in [1.5,2]:print(a['bore'],a['slope'],a['trialMargin'],a['minSlope'],a['plungeDeficit'])
print(min(a['insideMargin']for a in flanks),min(a['outsideMargin']for a in flanks))

