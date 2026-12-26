from study14 import *
def tests():
 for case in ['F_black','R_miss','R_deep','F_drop','R_black','F_deep']:
  pol='lateLN2'if case=='R_miss'else 'rot02'
  for tag,opts in [('fine',dict(dt_us=10)),('mid',dict(dt_us=25)),('long',dict(limb='all',lag_us=5000,slack_deg=.02,ms=1000)),('hip8',dict(limb='hip8')),('noRN',dict(limb='noRN')),('lh4',dict(limb='lh4')),('rightgap',dict(limb='all',lag_us=5000,slack_deg=.2)),('longgap',dict(limb='all',lag_us=10000,slack_deg=1.164)),('overlap',dict(limb='all',lag_us=2000,slack_deg=0,fade_us=5000)),('pre',dict(free_mm=0,delay_us=0))]:
   yield dict(case=case,tag=tag,policy=pol,**opts)
 for case in ['F_black','R_miss']:
  for name in names:
   yield dict(case=case,tag='except'+name,policy='rot02' if case=='F_black'else 'lateLN2',limb='except'+name)
if __name__=='__main__':run('extra',tests())
