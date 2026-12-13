from flint import arb as A
def yaw_lift_ok(angle,drift,selected):
 # On a continuous lift, |angle| <= 2pi. For rejected roots the two
 # closest distances to 2pi Z are |angle| and 2pi-|angle|.
 a=abs(angle)
 if not (drift>=0 and a<2*A.pi()):return False
 if selected:return a+drift<A('0.75')
 return a-drift>A('0.75') and 2*A.pi()-a-drift>A('0.75')
