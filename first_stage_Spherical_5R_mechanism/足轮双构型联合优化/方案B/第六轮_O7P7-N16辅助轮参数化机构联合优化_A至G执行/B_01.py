from meter import *
m=j('B',P/'signed.json');q=Path(m['C_同点原始向量.npz']).parent
g=j('B',q/'B_唯一端点四项改善与滚动.json');print('models',str(g['model_points'])[:1400]);print('body',g['body'],g['position_input_error_m'], g['rotation_input_error_rad']);v=j('B',Path(m['03_同任务效率载荷与工程接口.json']));print(v['w0_and_KI']);print(j('B',Path(m['A_450端点原键重建.json']))['complete'].keys())
z=j('B',Path(m['A_Q1速度和三域.json']));print(z['branches'][0]);print(z['Q1_static']['C'].keys())
s=one('B',BASE,'*空间协调降足与偏航窗口效率');print('\n'.join(k for k in txt('B',s/'tangent.py').splitlines() if 'actuat' in k or 'gain' in k or 'N16' in k or 'polar' in k or 'crank' in k))
print('\n'.join(x for x in txt('B',Path(m['Paraxis_O7P7-N16辅助轮参数化机构联合优化研究_正式研究提案_v1.0a_待联合审核.md'])).splitlines() if '滚子' in x and 'δ' in x))
print(j('B',Path(m['B_12证书与同任务见证.json']))['F0_D2_B02'].keys())
