"""按统一的收盘回撤门槛重建纳指两次事件。仅使用本研究包内的数据。"""
import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
with (ROOT.parent / "历史" / "nasdaq_daily.csv").open(encoding="utf-8-sig") as source:
    observations = list(csv.DictReader(source))
dates = [row["date"] for row in observations]
prices = [float(row["close"]) for row in observations]
assert len(dates) == 3023 and dates == sorted(set(dates)) and min(prices) > 0


def change(end, start):
    return round(100 * (prices[end] / prices[start] - 1), 4)


def save(name, records):
    with (ROOT / name).open("w", newline="", encoding="utf-8-sig") as out:
        writer = csv.DictWriter(out, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)


events, windows, paths = [], [], []
for year in [1998, 2000]:
    for threshold in [15, 20, 25]:
        trigger = next(i for i in range(251, len(prices))
                       if dates[i].startswith(str(year))
                       and prices[i] <= max(prices[i-251:i+1]) * (1 - threshold/100))
        peak = max(range(trigger-251, trigger+1), key=prices.__getitem__)
        recovery = next((i for i in range(trigger+1, len(prices))
                         if prices[i] >= prices[peak]), None)
        end = recovery if recovery is not None else len(prices) - 1
        trough = min(range(trigger, end+1), key=prices.__getitem__)
        base = {"案例年": year, "门槛百分比": threshold, "触发日": dates[trigger]}
        events.append({
            **base, "旧高日期": dates[peak], "旧高收盘": prices[peak], "触发收盘": prices[trigger],
            "触发时距旧高百分比": change(trigger,peak), "触发后至修复或尾日最低日期": dates[trough],
            "最低点距触发交易日": trough-trigger, "最低点距旧高百分比": change(trough,peak),
            "首次收复旧高日期": dates[recovery] if recovery is not None else "",
            "收复旧高所需交易日": recovery-trigger if recovery is not None else "",
            "本段观察末日": dates[end], "至观察末日交易日": end-trigger,
        })
        for horizon in [21, 63, 76, 84, 126, 252]:
            i = trigger + horizon
            windows.append({**base, "交易日数": horizon, "窗口末日": dates[i],
                            "触发到窗口末收益百分比": change(i,trigger),
                            "窗口末距旧高百分比": change(i,peak),
                            "窗内曾收复旧高": int(recovery is not None and recovery <= i)})
        if threshold == 20:
            for h in range(253):
                i = trigger + h
                paths.append({**base, "交易日数": h, "日期": dates[i], "指数收盘": prices[i],
                              "距触发收盘百分比": change(i,trigger), "距旧高百分比": change(i,peak)})

save("历史事件与修复.csv", events)
save("分窗收益与阈值敏感性.csv", windows)
save("两次历史日路径.csv", paths)
print(f"已重建 {len(events)} 个事件定义、{len(windows)} 个观察窗、{len(paths)} 条图表数据。")
