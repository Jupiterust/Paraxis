from study14 import *
def tests():
 for case in ['R_deep','F_drop','R_miss','F_black','F_deep','R_black']:
  policy='lateLN2'if case=='R_miss'else 'rot02'
  for tag,opts in [('ten',dict(limb='noRN',lag_us=2000,slack_deg=0,ms=1000)),('tenPlay',dict(limb='noRN',lag_us=5000,slack_deg=.02,ms=1000)),('longFine',dict(limb='all',lag_us=5000,slack_deg=.02,ms=1000,dt_us=25))]:
   yield dict(case=case,tag=tag,policy=policy,**opts)
if __name__=='__main__':run('hold',tests())
