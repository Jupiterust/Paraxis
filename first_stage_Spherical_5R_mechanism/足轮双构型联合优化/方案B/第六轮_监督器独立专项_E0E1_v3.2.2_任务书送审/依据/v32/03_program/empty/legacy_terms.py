from payload import synthetic
from ports import native,consume
@native("proxy_from_points")
def distance_components_from_points(design, world, hip,*,_v3_permit):
    consume('proxy_from_points','legacy_terms.distance_components_from_points',_v3_permit)
    return synthetic('proxy_from_points',_v3_permit)
@native("n16_proxy")
def geometry(g,f,k,peer,n=1025,*,_v3_permit):
    consume('n16_proxy','legacy_terms.geometry',_v3_permit)
    return synthetic('n16_proxy',_v3_permit)
@native("n16_inverse")
def inverse(g,q,load=None,*,_v3_permit):
    consume('n16_inverse','legacy_terms.inverse',_v3_permit)
    return synthetic('n16_inverse',_v3_permit)
