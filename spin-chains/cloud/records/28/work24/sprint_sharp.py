"""Short higher-rank run checked with the charge-improved symmetric-scan discretization bound."""
import sys
import sprint_gap as s
from sharp_gap import enable
from fractions import Fraction as F
enable()
if __name__=='__main__':
    times=sorted(set(s.read(1))&set(s.read(2))) if sys.argv[1]=='all' else [F(z) for z in sys.argv[1].split(',')]
    s.lc.output(times,[int(z) for z in sys.argv[2].split(',')],int(sys.argv[3]),s.lc.folder/sys.argv[4],F(sys.argv[5]) if len(sys.argv)>5 else F(0))
