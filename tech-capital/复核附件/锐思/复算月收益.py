"""用 Python 标准库复算科创板月收益。可选参数为一张原字段 CSV。"""
import argparse
import csv
from collections import defaultdict
from datetime import date
from decimal import Decimal
from itertools import groupby
from math import prod
from pathlib import Path
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
FIELDS = ["股票代码", "证券简称", "首月末", "末月末", "月数", "累计个股收益_%", "累计表内等权收益_%", "累计收益差_百分点", "相对连乘指数变化_%", "累计表内无风险收益_%"]

def read_months(source):
    groups = defaultdict(list)
    index_by_date = {}
    with source.open(encoding="utf-8-sig", newline="") as file:
        for row in csv.DictReader(file):
            stamp = date.fromisoformat(row["Date"])
            index = (Decimal(row["MRetEq"]), Decimal(row["MonRfRet"]))
            if index_by_date.setdefault(stamp, index) != index:
                raise ValueError(f"{stamp} 的市场或无风险收益在个股之间不一致")
            groups[row["StkCd"]].append((stamp, row["LStkNm"], Decimal(row["MonRet"]), *index))

    for code, rows in sorted(groups.items()):
        rows.sort()
        months = [v.year * 12 + v.month for v, *_ in rows]
        if any(b != a + 1 for a, b in zip(months, months[1:])):
            raise ValueError(f"{code} 存在重复月或缺月，无法按连续窗口复算")
    return groups

def summarize(code, rows):
    stock, market, cash = (prod(1 + row[i] for row in rows) for i in (2, 3, 4))
    rates = [stock - 1, market - 1, stock - market, stock / market - 1, cash - 1]
    return [code, rows[-1][1], rows[0][0], rows[-1][0], len(rows), *(f"{value*100:.4f}" for value in rates)]

def write_table(destination, fields, rows):
    with destination.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(fields)
        writer.writerows(rows)

def month_end_drawdown(rows, column, base_date):
    value = peak = Decimal(1)
    peak_date = base_date
    worst = Decimal(0)
    worst_dates = (base_date, base_date)
    for row in rows:
        value *= 1 + row[column]
        if value >= peak:
            peak, peak_date = value, row[0]
        decline = value / peak - 1
        if decline < worst:
            worst, worst_dates = decline, (peak_date, row[0])
    return [*worst_dates, f"{worst*100:.4f}"]

def verify_and_summarize_archive(short_groups):
    source = BASE / "RESSET_STIBMONRET_1.csv"
    with ZipFile(BASE / "RESSET 科创板_科创板月收益.zip") as archive:
        if source.read_bytes() != archive.read(source.name):
            raise ValueError("本地 CSV 与下载压缩包内容不同")
    groups = read_months(source)
    if sum(map(len, groups.values())) != 247:
        raise ValueError("记录数与本次下载回执不一致")
    for code, subset in short_groups.items():
        if groups[code][-3:] != subset:
            raise ValueError(f"{code} 的3个月预览与实际下载不同")

    years = []
    for code, rows in sorted(groups.items()):
        for year, group in groupby(rows, key=lambda r: r[0].year):
            period = list(group)
            label = "完整日历年" if len(period) == 12 else "当年可用月"
            if period[0][0] == rows[0][0]:
                label = "上市首年（含上市月）"
            years.append([year, label, *summarize(code, period)])
    write_table(BASE / "分年原口径月收益连乘.csv", ["年份", "期间", *FIELDS], years)

    drawdowns = []
    for code, subset in sorted(short_groups.items()):
        baseline = groups[code][-4][0]
        drawdowns.append([code, subset[-1][1], *month_end_drawdown(subset, 2, baseline)])
    code = sorted(short_groups)[0]
    drawdowns.append(["MRetEq", "科创板等权", *month_end_drawdown(short_groups[code], 3, groups[code][-4][0])])
    write_table(BASE / "短窗月末最大回撤.csv", ["代码", "名称", "窗口内峰值日", "窗口内谷值日", "月末最大回撤_%"], drawdowns)

    chip = [r for r in groups["688256"] if r[0].year == 2026]
    split_month = [r for r in chip if r[0].month == 5]
    sensitivity = []
    for label, period in [("2026年5月", split_month), ("2026年1至10月", chip)]:
        before = prod(1 + row[2] for row in period)
        after = before * Decimal("1.49")
        sensitivity.append([label, f"{(before-1)*100:.4f}", "1.49", f"{(after-1)*100:.4f}"])
    write_table(BASE / "寒武纪单次转增敏感性.csv", ["窗口", "原字段连乘_%", "5月8日股数变动因子", "仅调转增不计现金_%"], sensitivity)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=BASE / "STIBMONRET_202608-202610.csv")
    source = parser.parse_args().source
    groups = read_months(source)
    short_output = [summarize(code, rows) for code, rows in sorted(groups.items())]
    write_table(source.with_name(source.stem + "_累计收益.csv"), FIELDS, short_output)
    if source.resolve() == BASE / "STIBMONRET_202608-202610.csv":
        verify_and_summarize_archive(groups)
    for result in short_output:
        print(*result)
