from predict import *
def loc(label,j):
 p=Path(f'R{label[1:]}/{j}.npz')
 if label.startswith('V') and p.is_file():return p
 return Path(f'{label}/{j}.npz')
p=Path('predict.py').read_text('utf-8-sig')
exec(p[p.index('def read('):p.index('def calc(')].replace("f'{label}/{j}.npz'",'loc(label,j)'))
s=Path('audit.py').read_text('utf-8-sig')
exec(s[s.index('from collections'):s.index("if __name__")].replace("f'{label}_input.npz'","f'R{n}_input.npz'").replace("f'actual","f'finalActual").replace("f'recheck","f'finalCheck"))
m=count()
for n in [17,19]:
 h=np.load(f'R{n}_input.npz')['ids'];assert set(h)=={int(q.stem)for q in Path(f'R{n}').glob('*.npz')}
 a=audit(n)
 m.update({f'v{n}':a[0],f'r{n}':len(h),f'rate{n}':a[1],f'pass{n}':a[2]})
assert m['static']+m['v17']+m['v19']+m['r17']+m['r19']+m['fail']==m['calls']
save('meter.csv',[m]);print(m)
s=Path('encoder.py').read_text('utf-8-sig')
exec(s[s.index('def encoder'):])
