"""Matched-load comparisons. Use nominal unmodified and equal-clearance references."""
from contact14 import *
profiles=trial(0)
grids=(24,32,40)
keys=['in_peak','out_peak','angle','bore','boreP99','R5']
def rowkey(r):
    return tuple(map(int,[r[k] for k in ['grid','idx','ci','co','L','a','b']]))
def compare(rows):
    lookup={rowkey(r):r for r in rows}
    assert len(rows)==len(lookup)==len(grids)*len(W)*len(profiles)
    replay=[]
    for r in read('E:/Paraxis/M4LR13_20261217/arm/stress.csv'):
        if rowkey(r) in lookup:
            s=lookup[rowkey(r)]
            err=max(abs(float(r[k])-float(s[k])) for k in keys+['R35','eye','farEye','fork','whole'])
            assert err<1.e-7
            replay.append(dict(prev=r['column'],column=s['column'],maxErr=err))
    save('replay13',replay)
    print('L13 matched rows',len(replay),'max err',max(r['maxErr'] for r in replay))
    pairs=[];summary=[];mesh=[];robust=[]
    for p in profiles:
        config=dict(zip(('ci','co','L','a','b'),p))
        for ref,base in [('origin',profiles[0]),('straight',(p[0],0,3,0,0))]:
            effects={}
            for nt in grids:
                group=[]
                for idx in range(len(W)):
                    r=lookup[nt,idx,*p];s=lookup[nt,idx,*base]
                    assert all(r[k]==s[k] for k in ['tag','load','ix','mirror','motor','scene'])
                    pair=dict(**config,ref=ref,grid=nt,idx=idx,column=r['column'],base=s['column'],tag=r['tag'],load=r['load'])
                    for k in keys:
                        pair[k]=float(r[k])
                        pair[k+'_diff']=float(r[k])-float(s[k])
                        pair[k+'_pct']=100*pair[k+'_diff']/float(s[k])
                    pairs.append(pair);group.append(pair)
                out=dict(**config,ref=ref,grid=nt)
                for k in keys:
                    effects[nt,k]=np.array([r[k+'_diff'] for r in group])
                    out[k+'_up']=sum(r[k+'_diff']>0 for r in group)
                    for suffix in ('','_diff','_pct'):
                        j=k+suffix
                        worst=max(group,key=lambda u:u[j])
                        out[j+'_max']=worst[j]
                        out[j+'_col']=worst['column']
                summary.append(out)
            stable=dict(**config,ref=ref)
            for k in keys:
                a=np.array([effects[nt,k]for nt in grids])
                stable[k+'_all_down']=np.all(a<0,axis=0).sum()
                stable[k+'_all_up']=np.all(a>0,axis=0).sum()
                stable[k+'_flip']=((a.min(0)<0)&(a.max(0)>0)).sum()
                stable[k+'_worst']=a.max()
                stable[k+'_worst_col']=lookup[grids[a.argmax()//len(W)],a.argmax()%len(W),*p]['column']
                stable[k+'_32to40_flip']=sum(a[1]*a[2]<0)
            robust.append(stable)
        for idx in range(len(W)):
            a,b,c=[lookup[nt,idx,*p] for nt in grids]
            d=dict(**config,idx=idx,tag=a['tag'],load=a['load'],coarse=a['column'],mid=b['column'],fine=c['column'])
            for k in keys:
                d[k+'_24to32_pct']=100*(float(b[k])/float(a[k])-1)
                d[k+'_32to40_pct']=100*(float(c[k])/float(b[k])-1)
            mesh.append(d)
    mesh_max=[]
    for p in profiles:
        d=dict(zip(('ci','co','L','a','b'),p))
        group=[x for x in mesh if all(x[k]==v for k,v in d.items())]
        assert len(group)==len(W)
        for k in keys:
            for suffix in ('_24to32_pct','_32to40_pct'):
                t=k+suffix
                z=max(group,key=lambda r:abs(r[t]))
                d[t+'_absmax']=abs(z[t])
                d[t+'_idx']=z['idx']
        mesh_max.append(d)
    save('mesh_max',mesh_max)
    for name,data in zip(('paired','summary','mesh','robust'),(pairs,summary,mesh,robust)):save(name,data)
    for t in summary:
        if t['grid']!=40 or t['ref']!='origin':continue
        print(*[t[z]for z in ['ci','a','b']],*[f"{t[k+'_max']:.3f}({t[k+'_up']},{t[k+'_diff_max']:+.3f},{t[k+'_pct_max']:+.2f}%)"for k in keys])
if __name__=='__main__':compare(read('stress.csv'))
