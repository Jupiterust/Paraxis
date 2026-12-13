"""Data providers. Both feed the same bound entry and protocol."""
import ports
from protocol import demand,digest
def synthetic(kind,marker):
 tag=ports.session.p[marker[0]]['tag']
 if kind=='lower_closed':
  import geometry_ops,legacy_terms
  geometry_ops.planar_inverse([],[],{},_slot=tag)
  legacy_terms.distance_components_from_points({},[],[],_slot=tag)
 return dict(empty=True,kind=kind,tag=tag)
def launch(mode,source):
 demand(mode in ('EMPTY','CASE'),'mode')
 import geometry_ops as go,legacy_terms as lt,proof
 if mode=='CASE':
  # Only a separately approved source adapter may supply the verified G0 context.
  demand(source is not None,'no case adapter')
  return go.run(source.context,source.index)
 demand(source is None,'empty source')
 for i in range(8):
  sample=['empty',i//2]
  ports.target=digest(sample)
  go.lower_closed(sample,i,[],[],{},[],_slot=i)
 go.analytic_state({},[],[],{},_slot='LR')
 for side in 'LR':lt.inverse(dict(side=side),[],_slot=side)
 for side in 'LR':lt.geometry(dict(side=side),{},{},{},n=1025,_slot=side)
 ports.save('original',dict(normal=['left','right'],passed=False))
 proof.assemble({},{},_slot='LR');proof.bound({},{},{},_slot='LR')
