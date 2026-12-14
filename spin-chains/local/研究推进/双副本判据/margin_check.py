"""Certified inverse count/margin bounds for the two-copy moment witness."""
import json
from fractions import Fraction as F
from pathlib import Path

from certify_window import envelope

HERE = Path(__file__).resolve().parent
GRID = 10**24


def outward(x, up):
    return F(-(-x*GRID).__floor__() if up else (x*GRID).__floor__(), GRID)


def j_bounds(z, order=240):
    """J(z) = sum z^n/[2n(2n-1)]. All multiplications are enclosed."""
    assert 0 <= z < 1
    lower = upper = F(0)
    power_lo = power_hi = F(1)
    for n in range(1, order+1):
        power_lo = outward(power_lo*z, False)
        power_hi = outward(power_hi*z, True)
        den = (2*n)*(2*n-1)
        lower += outward(power_lo/den, False)
        upper += outward(power_hi/den, True)
    den_next = (2*order+2)*(2*order+1)
    return lower, upper + outward(power_hi*z/(den_next*(1-z)), True)


def margin_for_count(x, y, size, count):
    """If at most count-1 are bad, lower bounds on the remaining (good) group."""
    used = count-1
    xx = (size*x-used)/(size-used)
    yy = (size*y-used)/(size-used)
    assert 0 < xx <= 1 and 0 <= yy < 1
    # F(xx) - F(1-yy) = J(yy) - J(1-xx).
    yl, yu = j_bounds(yy)
    xl, xu = j_bounds(1-xx)
    return {"at_least": count, "residual_X": xx, "residual_Y": yy,
            "threshold_lower": yl-xu, "threshold_upper": yu-xl}


def main():
    raw = json.loads((HERE/'certified_window.json').read_text(encoding='utf8'))
    bounds = {}
    for key, deriv in [('X','M4_X'),('Y','M4_Y')]:
        nodes = [tuple(map(F, row[key])) for row in raw['nodes']]
        # Max(-moment) supplies the lower bound throughout the closed time window.
        _, _, upper = envelope([(-hi,-lo) for lo,hi in nodes], F(raw[deriv]))
        bounds[key] = -upper

    window = margin_for_count(bounds['X'], bounds['Y'], 2, 1)
    # These two moment assumptions are hypothetical for the half-line.
    shell = [margin_for_count(F(1,3), F(4,5), 11, n) for n in (1,2,3)]
    assert window['threshold_lower'] > F(78,1000)
    assert shell[0]['threshold_lower'] > F('0.09993')
    assert shell[1]['threshold_lower'] > F('0.03576')
    assert shell[2]['threshold_upper'] < 0
    result = {"source_window":"certified_window.json","window":["255/16","257/16"],
              "sites":[6,7],"window_moment_lowers":bounds,
              "certified_window_count":window,
              "conditional_shell":{"sites":[30,40],"time":400,"X_lower":"1/3",
                                   "Y_lower":"4/5","counts":shell}}
    print("window", {k:float(v) for k,v in bounds.items()}, float(window['threshold_lower']))
    print("conditional", [float(row['threshold_lower']) for row in shell])
    (HERE/'margin_results.json').write_text(json.dumps(result,default=str,indent=2)+'\n',encoding='utf8')


if __name__ == '__main__':
    main()
