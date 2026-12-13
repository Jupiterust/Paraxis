from payload import synthetic
from ports import native,consume
@native('bound')
def bound(z,w,report,*,_v3_permit):
 consume('bound','proof.bound',_v3_permit)
 return synthetic('bound',_v3_permit)
@native('assemble')
def assemble(z,raw,*,_v3_permit):
 consume('assemble','proof.assemble',_v3_permit)
 return synthetic('assemble',_v3_permit)
