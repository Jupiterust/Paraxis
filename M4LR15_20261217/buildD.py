from build15 import *
if __name__=='__main__':
 old={i:q for i,(q,x)in loadset('J15B_fitted').items()}
 sh={i:q for i,(q,x)in loadset('changes15C').items()if i.endswith('_monobloc')}
 mods={**sh,**{i:q for i,q in old.items()if i.endswith('_cap')}}
 assert len(mods)==8
 trial=export('J15D_fitted',{**old,**sh})
 pairs('jointPairsD',trial,mods)
 full={i:q for i,(q,x)in loadset(l14/'L14C_E0').items()}
 full=export('L15D_E0',{**full,**mods})
 pairs('pairs15D',full,mods)

