"""Verify the uniform exponential rate and export outward-rounded finite bounds."""
from volume import kernel,volume,F,D,GRID,HERE,csv


def exp_upper(x):
    assert 0<=x<10
    term=total=F(1)
    for j in range(1,49):
        term*=x/j
        total+=term
    return total+term*x/49/(1-x/50)


def verify_speed():
    rate=F(121,100)
    v=F(1911,1000)
    x=rate/GRID
    # Even Taylor polynomial is an upper bound for exp(-x).
    q=1-x+x*x/2-x**3/6+x**4/24
    bounds=kernel(12)
    assert bounds[0]==0 and bounds[-1]==D
    terms=[(b-a)*q**i for i,(a,b) in enumerate(zip(bounds,bounds[1:]))]
    assert min(terms)>=0
    test=exp_upper(12*rate/v)*sum(terms)/(D*rate)
    assert test<1
    print('Laplace multiplier',float(test),'speed',float(v),'volume ratio',float(v/(1+v)))


def up(x):
    return str(-((-x*10**14).__floor__()))+'e-14'


if __name__=='__main__':
    verify_speed()
    with (HERE/'echo.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['d','time','pnum','old_upper','new_upper'])
        for d,spans in [(28,(12,)*7),(29,(12,)*6+(11,)),(30,(12,)*5+(11,)*2)]:
            for t in [130,133.5,135,138.25,141.5,144.5]:
                for p in [2,1]:
                    prev=min(volume(t,p,d,spans=(b,)*((112-d)//b)) for b in [6,7,8])
                    new=volume(t,p,d,spans=spans)
                    assert 0<new<prev
                    w.writerow([d,t,p,up(prev),up(new)])
