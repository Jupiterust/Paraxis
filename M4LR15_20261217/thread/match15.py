from flank15 import *
rows=[]
for e in (0,1,-1):
    c=shape('C',e);b=shape('B',e)
    g={**c,'ID':'D','yRoom':b['yRoom']}
    stop=2.30-.01*e
    assert stop-g['Y']-p/4-g['d']>=g['h']==g['U']
    assert np.array_equal(mesh(g),mesh(c))
    rows.append(g)
    print(e,g['yRoom'],stop-g['Y']-p/4-g['d']-g['h'])
out('equivalent',rows)
