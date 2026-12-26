from study14 import *
def tests():
 for case in ['F_drop','R_miss']:
  policy='lateLN2'if case=='R_miss'else 'rot02'
  for lag,slack,dt in [(2,0,50),(2,.02,50),(3,.02,50),(4,.02,50),(8,.02,50),(10,.02,25),(2,.02,25)]:
   yield dict(case=case,tag=f's{lag}p{int(100*slack)}d{dt}',policy=policy,limb='all',lag_us=lag*1000,slack_deg=slack,ms=1000,dt_us=dt)
if __name__=='__main__':run('timing',tests())
