"""Integrate the smallest valid mean enclosure from overlapping pairs of verified nodes."""
from bisect import bisect_left, bisect_right
from windows import F, OUT, cf, center_window, csv, lower_curvature, single, sources

def upper_mean(d, law, pieces):
    left, right = center_window(d, law)
    tables = [set().union(*(set(t for t,r in z[2].items() if f'u{d}' in r) for z in sources(p,True))) for p in (2,1)]
    radius = F(1,2)
    times = sorted(t for t in tables[0]&tables[1] if left-radius <= t <= right+radius and (120*t).denominator==1)
    assert left in times and right in times and all(r-l<=radius for l,r in zip(times,times[1:]))
    values = [single(2,t,d,pieces,True)[1]-single(1,t,d,pieces,True)[0] for t in times]
    ks = [lower_curvature(l,r,d,True) for l,r in zip(times,times[1:])]
    speed = F(186603,100000)
    upper = F(0)
    grid = 10**12
    subdivisions = 2
    for i,(t,u) in enumerate(zip(times,times[1:])):
        if t<left or u>right:
            continue
        candidates = []
        for j in range(bisect_left(times,u-radius),i+1):
            for k in range(i+1,bisect_right(times,times[j]+radius)):
                if all(v is not None for v in ks[j:k]):
                    candidates.append((j,k,max(ks[j:k])))
        for s in range(subdivisions):
            width = (u-t)/subdivisions
            mid = t+(s+F(1,2))*width
            bound = min(values[i]+speed*(mid-t),values[i+1]+speed*(u-mid))
            for j,k,curvature in candidates:
                l,r=times[j],times[k]
                chord=((r-mid)*values[j]+(mid-l)*values[k])/(r-l)
                correction=curvature*((mid-l)*(r-mid)-width**2/12)/2
                bound=min(bound,chord+correction)
            upper+=F((bound*width*grid).__ceil__(),grid)
    return [d,law,str(left),str(right),len(times),cf.core.outward(upper/(right-left),True,10**8)]

if __name__=='__main__':
    with (OUT/'overlap26.csv').open('w') as f:
        out=csv.writer(f);out.writerow(['d','power','left','right','nodes_with_collar','halfline_average_upper'])
        for law in ('3/2','2'):
            row=upper_mean(26,law,300);out.writerow(row);f.flush();print(row,flush=True)
