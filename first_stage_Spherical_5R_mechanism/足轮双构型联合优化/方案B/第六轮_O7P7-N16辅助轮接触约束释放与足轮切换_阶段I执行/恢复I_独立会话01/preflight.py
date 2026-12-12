from meter import *
stage='A';reserve(stage,'test logged dummy reservation','test',1,12)
try:
 reserve(stage,'expected zero denial','physical',1,0)
except PermissionError:pass
else:raise RuntimeError('zero bypass')
reserve(stage,'dummy failure','test',1,12)
try:raise ValueError('intentional dry arithmetic exception')
except ValueError as e:emit(stage,'failed',reason=str(e),physical=0)
reserve(stage,'dummy retry','test',1,12);emit(stage,'retry_ok',physical=0)
reserve(stage,'timeout sentinel with real child','test',1,12)
