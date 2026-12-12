from meter import *
m={k:Path(v) for k,v in j('A',P/'signed.json').items()};q=m['C_同点原始向量.npz'].parent;d=one('A',BASE,'*三轮支撑空间协调降足与偏航窗口效率');print(txt('A',d/'tangent.py')[:13500])
print(txt('A',q/'model.py')[:5000]);r=one('A',BASE,'*三轮支撑X终点空间切向能力');reserve('A','find retained full Jacobian data');print([x.name for x in r.iterdir()]);print([x.name for x in d.iterdir()][:100])
