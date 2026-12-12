"""Evaluate the delivered threshold table without reopening upstream geometry."""
import argparse
import sys
from b_boundary import *

def main():
    sys.stdout.reconfigure(encoding='utf-8')
    parser=argparse.ArgumentParser(description='Q1同点最低偏航消耗的内外界')
    parser.add_argument('--body-x',type=float,required=True,help='机身+X恢复率下限，mm/mm')
    parser.add_argument('--left-x',type=float,required=True,help='左足−X恢复率下限，mm/mm')
    parser.add_argument('--roll',type=float,help='Roll最大消耗上限，deg/mm')
    parser.add_argument('--h',type=float,help='名义H新下限，mm')
    a=parser.parse_args()
    assert all(v is None or np.isfinite(v) for v in vars(a).values())
    p=get(OUT/'A_Q1仿射映射与误差.json')
    h=get(OUT/'C_全域尺度与控制集合.json')
    print(json.dumps(query(p,h,a.body_x,a.left_x,a.roll,a.h),ensure_ascii=False,indent=2,default=encode))

if __name__=='__main__':
    main()
