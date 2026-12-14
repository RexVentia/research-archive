"""Check the sign claims using the exported node bounds and curvature budgets."""
import csv
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent


def verify(name, start, end, columns, sign, margin):
    # Prove sign*G >= margin on the requested closed window, including partial cells.
    start,end,margin = map(F,(start,end,margin))
    cursor = start
    values = []
    with (HERE/f"{name}.csv").open() as f:
        for row in csv.DictReader(f):
            t,u = F(row["left"]),F(row["right"])
            if u < start or t > end:
                continue
            assert t <= cursor <= u and t < u
            left,right = max(t,start)-t,min(u,end)-t
            a,b,k = (F(row[key]) for key in columns)
            a,b,h = sign*a,sign*b,u-t
            assert k > 0
            x = max(left,min(right,h/2-(b-a)/(k*h)))
            lower = a+(b-a)*x/h-k*x*(h-x)/2
            assert lower > margin, (name,t,lower)
            values.append(lower)
            cursor = t+right
    assert cursor == end and values
    print(name, str(start), str(end), "sign", sign, "minimum margin", float(min(values)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    # The archived replay supplies the initial positive prefix through 103.82982.
    ordinary = ("G0_lower","G1_lower","curv_upper")
    positive = ("G_left_lower","G_right_lower","G2_upper")
    negative = ("G_left_upper","G_right_upper","minus_G2_upper")
    verify("cells","103.82982",104,ordinary,1,0)
    verify("bridge_improved_cells",104,107,ordinary,1,0)
    verify("valley_cells",107,110,("G0_lower","G1_lower","K_upper"),1,0)
    verify("dressed_positive",110,"110.291",positive,1,"0.0000444")
    verify("dressed_early","130.1548","130.1548",negative,-1,"0.00001030")
    verify("dressed_early","130.272","130.572",negative,-1,"0.00001291")
    verify("dressed_early","4173/32","4173/32",negative,-1,"0.00100090")
    verify("dressed_window","132.676","133.5",negative,-1,"0.000039")
    verify("dressed_window",133,"133.5",negative,-1,"0.00474481")
    verify("dressed_window","133.5","133.5",negative,-1,"0.00922121")
    verify("window132",133,"133.5",("G0_upper","G1_upper","K_upper"),-1,"0.00020346")
    with (HERE/"dressed_intervals.csv").open() as f:
        nodes = {(F(r["t"]),int(r["d"])):r for r in csv.DictReader(f)}
    assert set(nodes) == {(t,d) for t in (130,132,F("133.5"),134,135) for d in (28,29,30)}
    for (t,d),row in nodes.items():
        lo = F(row["A_lower"])-F(row["B_upper"])
        hi = F(row["A_upper"])-F(row["B_lower"])
        assert F(row["G_lower"]) <= lo <= hi <= F(row["G_upper"])
        if d > 28:
            assert lo < 0 < hi
    assert F(nodes[134,28]["G_upper"]) < F("-0.00757390")
    assert F(nodes[135,28]["G_upper"]) < F("-0.00053869")
    print("Verified 15 snapshot intervals, including negative G28 at 134 and 135.")
