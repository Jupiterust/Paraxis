"""Prepare fast replays from the completed insulated native 254 component layout."""

import csv
from collections import defaultdict
from pathlib import Path

from scipy.optimize import linear_sum_assignment
import numpy as np

from paraxis_stage_e_native import OUT, WORK, read, tsv, write


def spec(tag):
    with (WORK/(tag+'.tsv')).open(encoding='utf-8',newline='') as f:
        rows=list(csv.reader(f,delimiter='\t'))
    excluded={r[1] for r in rows if r[0]=='hide'}
    tfs={r[2]:np.asarray(r[3:],float) for r in rows if r[0]=='base' and r[2] not in excluded}
    adds={}
    for r in rows:
        if r[0]=='add':
            adds[r[1]]=r[2]
            tfs[r[1]]=np.asarray(r[3:],float)
    return rows,tfs,adds


def main():
    seed=read(WORK/'Seed.json')
    _,tfs,parts=spec('E5_H_254')
    mapped={}
    names=defaultdict(list)
    for comp in seed['components']:
        comp['stem']=Path(comp['path']).stem
        names[comp['stem']].append(comp)
    keys=defaultdict(list)
    raw=read(WORK/'Read.json')
    old_names={r['name']:Path(r['path']).stem for r in raw['components']}
    original=read(WORK/'ModelMap.json')
    for k in tfs:
        if k in parts:
            name=parts[k].replace('E5_C3_AuxFit_Carrier','E5_C3_Aux_outboard_carrier')
        else:
            name='E5_'+old_names[original[k]]
        keys[name].append(k)
    mismatch=set(names)^set(keys)
    if mismatch:
        print('Named mismatch:',mismatch)
    assert not mismatch
    for name,target in keys.items():
        actual=names[name]
        assert len(actual)==len(target),(name,len(actual),len(target))
        val=np.array([[np.linalg.norm(a['transform']-tfs[b]) for b in target] for a in actual])
        ii,jj=linear_sum_assignment(val)
        assert val[ii,jj].max()<1e-7,(name,val)
        for i,j in zip(ii,jj):
            mapped[target[j]]=actual[i]['name'].removeprefix('E5_')
    ready=[]
    for a in read(WORK/'Plan.json'):
        tag=a['tag']
        if a['variant']!='current' or a['frame']['category']!='E2_horizontal':
            continue
        source,tfs,roles=spec(tag)
        assert set(tfs)==set(mapped)
        rows=[('source',str(OUT/'E5_seed_254_aux_short.SLDASM')),
             ('replace','E5_C3_Aux_outboard_carrier','E5_C3_AuxFit_Carrier')]
        rows += [('base',mapped[k].replace('C3_Aux_outboard_carrier','C3_AuxFit_Carrier'),k,*v) for k,v in tfs.items()]
        rows += [a for a in source if a[0] in ('measure','faces')]
        tsv(WORK/(tag+'.tsv'),rows)
        ready.append(tag)
    write(WORK/'FastMaps.json',mapped)
    print('Native reframe ready:',ready)


if __name__=='__main__':
    main()
