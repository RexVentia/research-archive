"""Simultaneous upper bounds on each member of a contiguous spatial block."""
from windows import F, OUT, cf, csv, lower_curvature, single


def full_cell(d, left, right, nodes):
    h = right-left
    slope_bound = lower_curvature(left, right, d, True)
    a, b = nodes[left], nodes[right]
    if slope_bound is None or slope_bound == 0:
        return max(a, b) + F(186603, 100000)*h/2
    location = F(1,2)+(b-a)/(slope_bound*h*h)
    x = min(F(1), max(F(0), location))
    return (1-x)*a+x*b+slope_bound*h*h*x*(1-x)/2


if __name__ == '__main__':
    times = [F(124)+F(i,24) for i in range(13)]
    with (OUT/'rectangle.csv').open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['d','left','right','halfline_sup_upper'])
        for d in range(20,28):
            nodes = {t: single(2,t,d,300,True)[1]-single(1,t,d,300,True)[0] for t in times}
            bound = max(full_cell(d,l,r,nodes) for l,r in zip(times,times[1:]))
            line = [d, str(times[0]), str(times[-1]), cf.core.outward(bound,True,10**9)]
            print(line,flush=True)
            writer.writerow(line)
            stream.flush()
