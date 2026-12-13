"""Data providers. Both feed the same bound entry and protocol."""
import ports
from protocol import demand,digest
def synthetic(kind,marker):
 ports.body_entered(marker)
 tag=ports.session.p[marker[0]]['tag']
 if kind=='lower_closed':
  import geometry_ops,legacy_terms
  geometry_ops.planar_inverse([],[],{},_slot=tag)
  legacy_terms.distance_components_from_points({},[],[],_slot=tag)
 return dict(empty=True,kind=kind,tag=tag)
def launch(mode,source):
 demand(mode=='EMPTY' and source is None,'case disabled')
 import geometry_ops as go,legacy_terms as lt,proof
 for i in range(8):
  sample=['empty',i//2]
  ports.target=digest(sample)
  if i==0 and ports.session.child=='normal':
   alias=go.lower_closed
   demand(alias is ports.registry['geometry_ops.lower_closed'],'alias')
   alias(sample,i,[],[],{},[],_slot=i)
  else:go.lower_closed(sample,i,[],[],{},[],_slot=i)
 go.analytic_state({},[],[],{},_slot='LR')
 for side in 'LR':lt.inverse(dict(side=side),[],_slot=side)
 for side in 'LR':lt.geometry(dict(side=side),{},{},{},n=1025,_slot=side)
 from protocol import capsule
 s=ports.session
 raw=ports.save('original',capsule(s.identity['key'],[s.outputs[i] for i in range(29)]))
 proof.assemble({},{},_slot='LR')
 ports.save('derivatives',dict(result=s.outputs[29],original=raw,adjudicated=False))
 proof.bound({},{},{},_slot='LR')
 h=ports.save('bounds',dict(result=s.outputs[30],original=raw,adjudicated=False))
 ports.save('verdict',dict(empty_only=True,bounds=h,adjudicated=True))
