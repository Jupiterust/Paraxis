from study14 import *
def tests():
 for case in ['R_deep','F_drop','R_miss','F_black','F_deep','R_black']:
  policy='lateLN2'if case=='R_miss'else 'rot02'
  for tag,which,delay,slack in [('omitRN1','exceptRN1',5000,.02),('omitRN2','exceptRN2',5000,.02),('gap2','all',5000,.2),('lag10','all',10000,.02),('gap1','all',5000,1.164),('lag15','all',15000,.02)]:
   yield dict(case=case,tag=tag,policy=policy,limb=which,lag_us=delay,slack_deg=slack,ms=1000)
if __name__=='__main__':run('margin',tests())
