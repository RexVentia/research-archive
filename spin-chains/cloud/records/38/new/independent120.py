from cert28 import F,out,up,decimal
from retime import proof
import csv
with (out/'sites120.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['d','lower','upper'])
    total=F(0)
    for d in range(18,36):
        row=proof(F(120),d,F(0),180);w.writerow([d,row[3],row[4]]);total+=F(row[4])
print('independent upper',decimal(up(total/18)))
