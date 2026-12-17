from joint7 import *
for tag in ['original','both','soft','mu02','mu05','P3']:
 b=base(1.85,1e4,1e3) if tag=='soft' else base()
 a=np.load(tag+'.npz')
 np.savez_compressed(tag+'_tray.npz',X=b[2],D=b[4]@a['f'],ix=a['ix'],flip=a['flip'])
