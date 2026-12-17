"""W candidate. Python stdlib. mm, N, N mm, MPa. Explicit suffixes for um, kN, degrees."""
from pathlib import Path
from math import pi,sin,cos,tan,asin,sqrt,radians,degrees
import csv,hashlib
base=Path('E:/Paraxis/M4LR16_20261217')
out=Path(__file__).resolve().parent
sha={f:h for h,f in (s.split('  ',1) for s in (base/'SHA256.txt').read_text().splitlines())}
def read(name):
    file=base/name
    assert hashlib.sha256(file.read_bytes()).hexdigest().upper()==sha[name]
    with file.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def dump(name,rows):
    with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    print(name,len(rows),rows[0])
v=[x for x in read('withdraw.csv') if x['e']=='2']
assert len(v)==3456
C={x['side']:float(x['C']) for x in read('threshold.csv')}
p=next(x for x in read('pin.csv') if x['label']=='T' and float(x['K'])==50000 and float(x['tilt'])==0)
F=float(p['P'])
K=F/(float(p['withdraw'])-.035)
U=.5*2.5**2*C['R']
def peak(k,g,eta):
    q=F+sqrt(F*F+2*k*(g*F+U*eta))
    assert abs(q*q/(2*k)-F*(g+q/k)-U*eta)<1e-9
    return q
for x in read('shock.csv'):
    if x['label']==x['kind']=='T' and float(x['K'])==50000:
        assert abs(peak(K,float(x['gap']),float(x['frac']))-float(x['P']))<1e-5
# Infer the previous axial excursion bound by algebraic inversion of withdraw.py
phase=radians(.02)
def ztravel(x):
    a=float(x['phi'])
    q=phase+a
    return 816.5*cos(q)-7600*sin(q)-802.5-2-2350*a-float(x['pin'])
assert min(map(ztravel,v))>=-1e-8
wob=max(ztravel(x)+6400*tan(float(x['phi'])) for x in v)
e=4+max(2350*tan(float(x['phi'])) for x in v)
print('K,U,wob,e',K,U,wob,e)
# Each axial dimension and width +/-5um, feature location 5um on each mating item.
# Width aperture worst case 25 um at each flank. Construct washer at shaft centre.
# Count cap eccentricity only on outer dogs.
amin=25-10
bmin=25-10-e
angA=asin(amin/5155)
angB=asin(bmin/6220)
seat=degrees(angA+angB)
gmax=80+4*5+wob
gmin=80-4*5-wob
print('phase,fit,gmin,max',seat,50-15-wob,gmin,gmax)
assert min(50-15-wob,gmin,30-15,100-10-wob)>0
rows=[]
for a in [.02,.05,.1,.15,.2,.36,.72,90]:
    rows.append(dict(error_deg=a,margin_deg=seat-a,lead_um=a*500/360,
        shaft_margin_center_um=amin,dog_margin_center_um=bmin,
        dog_margin_key_fixed_um=bmin-6220*sin(radians(a)),
        combinations=len(v),wobble_um=wob,offset_um=e,
        slotBottom_um=100-10-wob,washerToGroove_um=50-15-wob,
        ringInGroove_um=30-15,freeLow_um=gmin,freeHigh_um=gmax))
dump('phase.csv',rows)
# upper bound on stop angle from two opposite flanks per interface:
# choose inner witness at x=4.95 and outer at y=6.10, both in engagement.
# beyond asin((35+10+0.1)/r) one flank must interfere even with washer shift.
stop=degrees(asin(45.1/4950)+asin(45.1/6100))
nom=degrees(asin(30/5095)+asin(30/6200))
rows=[]
for side,c in C.items():
    for h in [2,5]:
        for name,turn in [('fixed',0),('selected',.15),('centred',nom),('limit',stop+.02),('flank_to_flank',2*stop)]:
            retreat=turn*500/360
            low=2.5-.1-(h/2+.7+10/360+retreat)/c
            high=2.5+.1+(h/2+.7+10/360)/c
            rows.append(dict(side=side,h_um=h,scenario=name,turn_deg=turn,retreat_um=retreat,
               min_kN=low,max_kN=high,recenterMin_kN=low+retreat/(2*c),
               recenterMax_kN=high+retreat/(2*c),roomAtFixed_deg=(.4*c-h/2-.7-10/360)*360/500))
dump('backlash.csv',rows)
# nominal inner key side overlap lost near shaft OD corner. Reduced at end travel.
# screening allowances in addition to +/- 5um: free radial float 35um; reduce width by 0.05mm.
rows=[]
for name,y,bore,notch in [('W',5.55,5.17,5.42),('B',5.80,5.58,5.68)]:
    for torque in [2000*.5/(2*pi),2500*.5/(2*pi),3000*.5/(2*pi),500,1000]:
        for part,r,w,h in [('key',4.80,sqrt(5.15**2-.78**2)-4.80-.05,.50-.01-max(0,gmax/1000-.04)),
                           ('dog',y,6.2-y-.05,.55-.01-gmax/1000)]:
            rows.append(dict(kind=name,part=part,T_Nmm=torque,oneFlank_N=torque/r,w_mm=w,h_mm=h,
                 mean_MPa=torque/r/w/h,notchWeb_mm=notch-bore-.01,
                 radialBottom_mm=y-notch-.01-.035-e/1000))
dump('flanks.csv',rows)
# gross uniform pressure with interrupted arc, dimensional reserves, no fillets
r0=4.75-.005
arc=2*pi-4*asin(.79/r0)-2*asin(1.05/r0)
A_b=.5*arc*((5.15-.005)**2-(4.78+.005+.04)**2)
A_s=arc*r0*(.50-.010)
A_w=.5*arc*((6.30-.005-.04)**2-(5.18+.005+.035)**2)
rows=[]
for mult in [0,.25,1,4,10]:
    for gap in [35,80,gmax]:
        for frac in [0,.05]:
            q=peak(K*mult,gap/1000,frac) if mult else F
            rows.append(dict(kRatio=mult,k_N_mm=K*mult,g_um=gap,eta=frac,P_N=q,
               arc_rad=arc,bear_mm2=A_b,shear_mm2=A_s,washer_mm2=A_w,
               lip_MPa=q/A_b,shear_MPa=q/A_s,ringWasher_MPa=q/A_w,
               quarterLip_MPa=4*q/A_b))
dump('catch.csv',rows)
print('stop nom',stop,nom,'bend strain',.76*(1/5.54-1/(5.17+.76)))

# Deliberate alternatives and a sensitivity bound on that custom clip
rows=[]
for stem in [4,8,16,36,72,180,360,720]:
    rows.append(dict(symmetric_positions=stem,halfPitch_deg=180/stem,
       lead_um=250/stem,nominalPitchAtR6_mm=12*pi/stem,
       lockable=180/stem<=seat,webAfter_1p56mm=12*pi/stem-1.56))
dump("index.csv",rows)
