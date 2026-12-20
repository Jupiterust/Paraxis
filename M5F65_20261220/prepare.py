from pathlib import Path
p=Path('E:/Paraxis/M5F64_20261220/prepare_release.py').read_text('utf-8-sig')
s=p.replace('m5f64','m5f65').replace('M5F64','M5F65').replace('F64.html','F65.html').replace('m5f63','m5f64').replace('M5F63','M5F64').replace('F63.html','F64.html').replace('m5f62','m5f63')
s=s.replace('M5-F64 外端动力学边界闭合与双减速比运动性能联合优化研究','M5-F65 双减速比真实承载基准统一与右足接载可靠性研究').replace('independent.csv summary.csv sensitivity.csv','corrected.csv summary.csv highspin.csv').replace('elastic=1083,steps=3442,interrupted_trial=1,fail=15,explicit=1101','elastic=2861,steps=7144,fail=0,explicit=2861').replace('explicit={poses}', 'explicit={poses},aborted=26,abort_dx_logged=180,tangent=12,touch_cases=2268')
s=s[:s.index('check64.py')]+'audit65.py check65.py continuity.py whole17.csv whole19.csv distribution.csv corrected.csv highspin.csv physical.csv neighbor.csv summary.csv calls65.csv meter.csv baseline/REPORT.md touch/REPORT.md center/REPORT.md touch/overall.csv '+s[s.index('SHA256.txt'):]
Path('prepare_release.py').write_text(s,encoding='utf8')
