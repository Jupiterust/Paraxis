from ports import native
@native('assemble')
def assemble(z,raw):
 raise RuntimeError('dry body forbidden')
@native('bound')
def bound(z,w,report):
 raise RuntimeError('dry body forbidden')
