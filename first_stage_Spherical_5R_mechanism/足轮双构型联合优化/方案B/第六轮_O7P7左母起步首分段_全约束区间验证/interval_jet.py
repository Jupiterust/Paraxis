"""Second order interval jets; run a lifted copy of the frozen, unmodified model."""
from types import SimpleNamespace
import mpmath as mp

iv=mp.iv


class Jet:
    __array_priority__=1000
    def __init__(self,v,d=0,dd=0):
        self.v,self.d,self.dd=iv.mpf(v),iv.mpf(d),iv.mpf(dd)
    def __add__(x,y):
        y=lift(y)
        return Jet(x.v+y.v,x.d+y.d,x.dd+y.dd)
    __radd__=__add__
    def __neg__(x):
        return Jet(-x.v,-x.d,-x.dd)
    def __sub__(x,y):
        return x+-lift(y)
    def __rsub__(x,y):
        return lift(y)+-x
    def __mul__(x,y):
        y=lift(y)
        return Jet(x.v*y.v,x.d*y.v+x.v*y.d,x.dd*y.v+2*x.d*y.d+x.v*y.dd)
    __rmul__=__mul__
    def __pow__(x,n):
        if not n:
            return Jet(1)
        if n==1:
            return x
        return Jet(x.v**n,n*x.v**(n-1)*x.d,
                   n*x.v**(n-1)*x.dd+n*(n-1)*x.v**(n-2)*x.d**2)
    def __truediv__(x,y):
        return x*lift(y)**-1
    def __rtruediv__(x,y):
        return lift(y)*x**-1
    def __abs__(x):
        if x.v>=0:
            return x
        if x.v<=0:
            return -x
        # Used only for the wheel-clearance value, never for H derivatives.
        return Jet(abs(x.v),iv.mpf(["-inf","inf"]),iv.mpf(["-inf","inf"]))
    def __eq__(x,y):
        y=lift(y)
        return x.v==y.v and x.d==y.d and x.dd==y.dd


def lift(x):
    return x if isinstance(x,Jet) else Jet(x)


def unary(x,z,p,pp):
    return Jet(z,p*x.d,p*x.dd+pp*x.d**2)


def sqrt(x):
    x=lift(x)
    r=iv.sqrt(x.v)
    return unary(x,r,1/(2*r),-1/(4*r**3))


def sin(x):
    x=lift(x)
    r=iv.sin(x.v)
    return unary(x,r,iv.cos(x.v),-r)


def cos(x):
    x=lift(x)
    r=iv.cos(x.v)
    return unary(x,r,-iv.sin(x.v),-r)


def atan2(y,x):
    y,x=lift(y),lift(x)
    n=x.v*y.d-y.v*x.d
    m=x.v**2+y.v**2
    nd=x.v*y.dd-y.v*x.dd
    md=2*(x.v*x.d+y.v*y.d)
    return Jet(iv.atan2(y.v,x.v),n/m,(nd*m-n*md)/m**2)


class Math:
    mpf=staticmethod(lift)
    sin=staticmethod(sin)
    cos=staticmethod(cos)
    sqrt=staticmethod(sqrt)
    atan2=staticmethod(atan2)
    @property
    def pi(self):
        return lift(iv.pi)


def lifted(frozen):
    """Rebind public math primitives in exact source code executed in fresh globals."""
    path=frozen.__file__
    orig=frozen.g
    geom=dict(vars(orig))
    engine=Math()
    geom.update(iv=engine,np=orig.np)
    from types import FunctionType
    for name,value in vars(orig).items():
        if isinstance(value,FunctionType) and value.__module__==orig.__name__:
            geom[name]=FunctionType(value.__code__,geom,name,value.__defaults__,value.__closure__)
    geom.update(enc=lambda x:Jet(float(x)),lower=lambda x:orig.lower(lift(x).v),
                upper=lambda x:orig.upper(lift(x).v), bounds=lambda x:orig.bounds(lift(x).v))
    scope=dict(vars(frozen))
    for name,value in vars(frozen).items():
        if isinstance(value,FunctionType) and value.__module__==frozen.__name__:
            scope[name]=FunctionType(value.__code__,scope,name,value.__defaults__,value.__closure__)
    scope.update(g=SimpleNamespace(**geom),iv=engine,enc=geom["enc"],
                 vector=lambda v:tuple(Jet(frozen.ivf(x)) for x in v),ivf=lambda x:Jet(frozen.ivf(x)))
    for short,full in dict(A="add",S="sub",M="mul",U="unit",D="dot",X="cross").items():
        scope[short]=geom[full]
    return SimpleNamespace(**scope)
