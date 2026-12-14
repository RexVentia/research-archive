"""Check the published breadth statistics without downloading any quotes."""
import csv
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parent / "复核附件" / "跨市场比较"


def rows(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def main():
    details = rows("十三家共同窗口收益.csv")
    summary = rows("十三家共同窗口广度.csv")
    if len(summary) != 5 or len(details) != 65:
        raise ValueError("窗口数或公司记录总数不符")
    for entry in summary:
        label = entry["窗口"]
        sample = [r for r in details if r["窗口"] == label]
        if len({r["代码"] for r in sample}) != 13 or len(sample) != 13:
            raise ValueError(f"{label} 的公司数或代码不符")
        gains = [float(r["个股价格收益_pct"]) for r in sample]
        margins = [float(r["个股减当地宽基_百分点"]) for r in sample]
        for r, gain, margin in zip(sample, gains, margins):
            if any(r[k] != entry[k] for k in ("起始收盘日", "结束收盘日")):
                raise ValueError(f"{label} 的窗口日期不符")
            if abs(gain - float(r["本地宽基收益_pct"]) - margin) > 2e-6:
                raise ValueError(f"{label} 的相对收益不符")
        checks = {
            "公司数": len(sample),
            "下跌家数": sum(g < 0 for g in gains),
            "跑输本地宽基家数": sum(m < 0 for m in margins),
            "个股价格收益中位数_pct": median(gains),
            "相对本地宽基中位数_百分点": median(margins),
        }
        for key, value in checks.items():
            if abs(value - float(entry[key])) > 1e-6:
                raise ValueError(f"{label} 的{key}不符")
        print(f"{label}核对通过，{checks['跑输本地宽基家数']} 家跑输本地宽基")


if __name__ == "__main__":
    main()
