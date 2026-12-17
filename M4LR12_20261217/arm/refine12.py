from solve12 import *
B,Pi,Ni,Ai,Di=ring(40,16,3)
S,*_=ring(40,16,3,True)
np.savez('C40.npz',B=B,S=S,Pi=Pi,Ni=Ni,Ai=Ai,Di=Di)
run(40,range(15),[(.02,15000,1,0)])
