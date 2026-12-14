"""Refined equal-radius endpoints for the all-series and D8_h025 thresholds."""
import csv
from cert import OUT,ROOT,read_rows,sharp,verify_group
if __name__=='__main__':
    data=read_rows(ROOT)
    output=[]
    for metric in ('T','P'):
        for series in ('D12_h05','D8_h025'):
            rows=[r for r in data if r[0]==series]
            result=verify_group(sharp(rows,metric),metric,granularity=1)
            output.append(result)
            print(result,flush=True)
    with (OUT/'thresholds_refined.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['metric','fixed_A_millionths','cert_B_lower_millionths','opposite_B_upper_millionths','obstruction_series','d','zA_num','bA_num','zB_num','bB_num','opposite_gap_lower_num','cell_visits'])
        w.writerows(output)
