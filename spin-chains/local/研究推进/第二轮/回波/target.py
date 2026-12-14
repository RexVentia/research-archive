"""Conditional local tolerances at late times, plus independent chain-length bounds."""
import csv
import gzip
import io
import sys
from zipfile import ZipFile
from volume import HERE,WORK,old,volume,GRID,D,F
sys.path.insert(0,str(WORK/'continuation'))
import prefix
from decide import ceilD,entropy as binary_entropy
from spherical28 import bound

SOURCE=HERE.parents[2]/'资料库原件/Arrival_and_Order_Evidence.zip'
TIMES=(160,170,180,190,200)


def up(x):
    return prefix.decimal(prefix.up(x))


def read(z,name):
    with gzip.open(io.BytesIO(z.read(name)),'rt') as f:
        return {(int(r['theta']),int(r['d'])):r for r in csv.DictReader(f)
                if int(r['d']) in (29,30) and int(r['theta']) in TIMES}


def entropy(row,p,d):
    # Define an exact hypothetical centre from the archived decimal inputs.
    y=F(row['occupation'])
    e=F(row['small_eigenvalue'])
    u=prefix.sqrtb(y*(1-y)-e*(1-e))[1]
    center={f'y{d}':str(y),f'u{d}':str(u)}
    radius=F(6 if p==2 else 3,100)
    return bound(center,radius,p==2,d,refinements=45)


def main():
    results={(t,d):[] for t in TIMES for d in (29,30)}
    with ZipFile(SOURCE) as z:
        for name in sorted(z.namelist()):
            if not name.startswith('horizon-front/') or not name.endswith('_p50.csv.gz'):
                continue
            a,b=read(z,name),read(z,name.replace('_p50','_p25'))
            for key in results:
                t,d=key
                results[key].append(entropy(a[key],2,d)-entropy(b[key],1,d))
    with (HERE/'targets.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['theta','d','N','pairs','finite_conditional_G_upper','A_trace','B_trace','halfline_conditional_G_upper'])
        for (t,d),values in results.items():
            assert len(values)==9
            for n in (151,163):
                spans=(12,)*((n-31)//12-(d-29))+(11,)*(d-29)
                assert sum(spans)==n-2-d
                v=[min(F(1,2),volume(t,p,d,n,spans)) for p in (2,1)]
                pad=sum(2*binary_entropy(ceilD(vol))[1] if vol<F(1,2) else F(7,5) for vol in v)
                row=[t,d,n,len(values),up(max(values)),*map(up,v),up(max(values)+pad)]
                w.writerow(row)
                print(row,flush=True)
    with (HERE/'padding.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['theta','A_vector_upper','B_vector_upper'])
        for t in (80,85,90,92,95,98,100,104,108):
            w.writerow([t,*[up(F(sum(old.forward(114,GRID,150,p)[1:t*GRID+1]),GRID*D)) for p in (2,1)]])


if __name__=='__main__':
    main()
