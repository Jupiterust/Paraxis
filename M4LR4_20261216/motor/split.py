from pocket import *
from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideClosed
for name in ['stock','P3','P4']:
 p=get(name+'.step')[0];s=ShapeUpgrade_ShapeDivideClosed(p);s.SetNbSplitPoints(1);s.Perform();q=s.Result()
 print(valid(q),props(q)-props(p))
 save('mesh'+name,[q])
