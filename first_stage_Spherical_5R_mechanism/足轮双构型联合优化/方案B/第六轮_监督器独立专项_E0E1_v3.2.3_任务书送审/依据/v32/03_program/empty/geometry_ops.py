from payload import synthetic
from ports import native,consume
@native('analytic_state')
def analytic_state(v,R,orig,par,*,_v3_permit):
 consume('analytic_state','geometry_ops.analytic_state',_v3_permit)
 return synthetic('analytic_state',_v3_permit)
@native('lower_closed')
def lower_closed(target,idx,orig,R,par,psi,*,_v3_permit):
 consume('lower_closed','geometry_ops.lower_closed',_v3_permit)
 return synthetic('lower_closed',_v3_permit)
@native('planar_inverse')
def planar_inverse(rel,normals,par,*,_v3_permit):
 consume('planar_inverse','geometry_ops.planar_inverse',_v3_permit)
 return synthetic('planar_inverse',_v3_permit)
