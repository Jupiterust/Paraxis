from merge12 import *
import json
base=Path(__file__).resolve().parent
T0=xf(np.eye(3),[0,0,-800])
A={s+str(j):T0@at6(ref,s,f'F{j}_0')for s in 'LR'for j in range(1,5)}
def inv(t):
 b=rot(t,'Body.hip_reference')@rot(ref,'Body.hip_reference').T
 return np.linalg.inv(xf(b,np.mean([frame(t,s)[0]for s in 'LR'],axis=0)))
if __name__=='__main__':
 print(phase)
 print(max(np.max(abs(inv(t)@at6(t,q[0],'F'+q[1]+'_0')-a))for t in scenes.values()for q,a in A.items()))
 (base/'motors.json').write_text(json.dumps({k:a.tolist()for k,a in A.items()},indent=1))
 for k,a in A.items():print(k,np.round(a[:3,:3],4).flatten(),a[:3,3],(a@[0,-42.1,0,1])[:3])
