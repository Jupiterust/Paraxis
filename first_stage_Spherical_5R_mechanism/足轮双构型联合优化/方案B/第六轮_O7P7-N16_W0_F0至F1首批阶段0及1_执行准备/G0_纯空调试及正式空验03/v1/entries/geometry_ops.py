from ports import native
@native('planar_inverse')
def planar_inverse(rel,normals,par):
 raise RuntimeError('dry body forbidden')
@native('lower_closed')
def lower_closed(target,idx,orig,R,par,psi):
 raise RuntimeError('dry body forbidden')
@native('analytic_state')
def analytic_state(v,R,orig,par):
 raise RuntimeError('dry body forbidden')
