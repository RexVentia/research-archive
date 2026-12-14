"""Pick one common sampled time per site for six original-tilt MPS runs."""
from pathlib import Path
import pandas as pd

here = Path(__file__).resolve().parent
front = here / 'horizon-front'
if not front.exists():
    front = here.parent / 'horizon-front'
modes = ['D8_h025', 'D12_h025_full', 'D12_h05', 'D16_h1over3_full',
         'D16_h025', 'D20_h1over3']
diffs = []
for mode in modes:
    gap = []
    for p in ('50', '25'):
        fname = next(front.glob(f'{mode}_p{p}.csv*'))
        data = pd.read_csv(fname, on_bad_lines='skip').dropna()
        data = data[(data.theta <= 800) & (data.d <= 100)]
        gap.append(data.set_index(['theta', 'd']).asymmetry)
    diffs.append((gap[0] - gap[1]).rename(mode))
comparisons = pd.concat(diffs, axis=1).dropna()
comparisons['max_across_modes'] = comparisons.max(axis=1)
chosen = comparisons.groupby('d').max_across_modes.idxmin().tolist()
out = comparisons.loc[chosen].reset_index().sort_values('d')
out.to_csv(here / 'common_negative_times.csv', index=False)
prefix = next(d - 1 for d in range(1, 101)
              if out.set_index('d').at[d, 'max_across_modes'] >= -.02)
print('consecutive distances, G < -0.02 in all six protocols:', prefix)
print(out[out.d.isin([14, 36, 60, 77, 78])].to_string(index=False))
