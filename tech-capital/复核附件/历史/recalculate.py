"""Rebuild annual series, as-of checkpoints and early-company sensitivity offline."""
from __future__ import annotations

import csv
from datetime import date, timedelta
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with (ROOT / name).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(v, 4) if isinstance(v, float) else v for k, v in row.items()})


def period_summary(records):
    peak_date, peak = records[0]
    trough_date, peak_before = peak_date, peak_date
    worst = 0.0
    for current, value in records:
        if value > peak:
            peak_date, peak = current, value
        drawdown = value / peak - 1
        if drawdown < worst:
            worst, peak_before, trough_date = drawdown, peak_date, current
    return peak_date, peak, peak_before, trough_date, worst


prices = [(row['date'], float(row['close'])) for row in read('nasdaq_daily.csv')]
assert len(prices) == 3023 and prices == sorted(prices)
assert len(dict(prices)) == len(prices) and min(x[1] for x in prices) > 0
assert max(abs(v2/v1-1) for (_,v1),(_,v2) in zip(prices,prices[1:])) < .20
ipos = {int(row['year']): row for row in read('ritter_ipo.csv')}
users = read('cnnic_users.csv')
annual = []
previous = None
for year, ipo in ipos.items():
    rows = [p for p in prices if p[0].startswith(str(year))]
    close = rows[-1][1]
    _, _, peak_before, trough, worst = period_summary(rows)
    year_users = [u for u in users if u['survey_date'].startswith(str(year))]
    annual.append({'year':year, 'last_date':rows[-1][0], 'nasdaq_close':close,
                   'calendar_return_pct': (close/previous-1)*100 if previous else '',
                   'within_calendar_year_drawdown_pct':worst*100,
                   'period_peak_date':peak_before,'period_trough_date':trough,
                   'us_ipos':ipo['number'],'us_ipo_mean_first_day_pct':ipo['mean_first_day_pct'],
                   'china_latest_survey_date':year_users[-1]['survey_date'] if year_users else '',
                   'china_users_10k':year_users[-1]['users_10k'] if year_users else ''})
    previous = close
write('annual_history.csv', annual)
checkpoints = ['1999-12-31','2000-03-10','2000-04-14','2000-12-29',
               '2001-12-31','2002-10-09','2003-12-31','2005-12-30']
snapshots = []
for cutoff in checkpoints:
    known = [p for p in prices if p[0] <= cutoff]
    peak_date, peak, max_peak, max_trough, worst = period_summary(known)
    # For checked 1999 year-end report its actual release (18 Jan 2000) is known.
    # For other reports use a delay of 90 days after survey end.
    def safe_date(row):
        if row['survey_date'] == '1999-12-31':
            return date(2000,1,18)
        return date.fromisoformat(row['survey_date']) + timedelta(days=90)
    known_users = [u for u in users if safe_date(u)<=date.fromisoformat(cutoff)]
    latest = known_users[-1]
    refyear = int(cutoff[:4])-1
    snapshots.append({'as_of':cutoff,'nasdaq_close':known[-1][1],'past_peak_date':peak_date,
                      'past_peak_close':peak,'distance_from_high_pct':100*(known[-1][1]/peak-1),
                      'max_dd_to_date_pct':100*worst,'max_dd_peak_date':max_peak,
                      'max_dd_trough_date':max_trough,'prior_complete_ipo_year':refyear,
                      'prior_year_ipo_count':ipos[refyear]['number'],
                      'prior_year_mean_first_day_pct':ipos[refyear]['mean_first_day_pct'],
                      'survey_date':latest['survey_date'],'users_10k':latest['users_10k']})
write('historical_asof.csv', snapshots)
assert dict(prices)['2000-03-10'] == 5048.62 and dict(prices)['2002-10-09'] == 1114.11

holdings = read('portal_return_indexes.csv')
wealth = {(r['ticker'],r['observation_date']):float(r['firm_wealth']) for r in holdings}
start, end = '2000-12-29','2002-12-31'
relative = {ticker:wealth[ticker,end]/wealth[ticker,start] for ticker in ['SOHU','NTES','SINA']}
bounds = {r['period']:r for r in read('cdc_price_bounds.csv')}
# Dec 2000 exact close unverified. The full calendar-year bounds necessarily cover it.
# Dec 2002 is bounded by the narrower published monthly range.
cdc_low = float(bounds['2002-12']['low_usd']) / float(bounds['2000']['high_usd'])
cdc_high = float(bounds['2002-12']['high_usd']) / float(bounds['2000']['low_usd'])
sensitivity = []
def add(label, low, high):
    sensitivity.append({'start':start,'end':end,'group':label,
                        'return_low_pct':(mean(low)-1)*100,'return_high_pct':(mean(high)-1)*100})
for ticker,value in relative.items():
    add(ticker, [value], [value])
add('CDC price bounds (no cash dividend in period)',[cdc_low],[cdc_high])
live_two = [relative['SOHU'],relative['NTES']]
all_three = list(relative.values())
add('SOHU+NTES (subsequently publicly traded)',live_two,live_two)
add('SOHU+NTES+SINA (including subsequently privatized)',all_three,all_three)
add('SOHU+NTES+SINA+CDC (including later Chapter 11)',all_three+[cdc_low],all_three+[cdc_high])
nas = dict(prices)
add('Nasdaq Composite price index',[nas[end]/nas[start]],[nas[end]/nas[start]])
write('sample_sensitivity.csv',sensitivity)
print(f"{len(prices)} daily closes; {len(annual)} years; {len(snapshots)} as-of dates; {len(sensitivity)} sensitivity rows.")
for row in sensitivity:
    print(f"{row['group']}: {row['return_low_pct']:.2f}% to {row['return_high_pct']:.2f}%")

