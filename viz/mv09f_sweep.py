"""New midpoint data and live sparse qualification on the MV-09E intervals."""
from concurrent.futures import ProcessPoolExecutor, as_completed

from mv08b import ROOT, atomic_json
from mv08b_report import write
from mv09a import native
from mv09e_sweep import CASES, LEVELS, forced, CENTERS

OUT=ROOT/'build/mv09f'
ARCHIVE=ROOT/'experiments/mv09f'
# Same h as MV-09E. Each midpoint has an entirely new five-voltage
# stencil, disjoint from the original integer grid even at the edges.
MIDPOINTS=(-1.5,-.5,.5,1.5)
DENSE=tuple(sorted(CENTERS+MIDPOINTS))
PLANS={'low':(-2,), 'center':(0,), 'high':(2,), 'center_high':(0,2),
       'ends':(-2,2), 'three':(-2,0,2), 'mv09e':CENTERS, 'dense':DENSE}


def support(centers):
    return tuple(sorted({j+k for j in centers for k in (-2,-1,0,1,2)}))


def sample(out,workers,centers):
    native(out)
    grid=support(centers)
    jobs=[(name,level) for level in ('fine','standard') for name in reversed(CASES)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tasks={pool.submit(forced,n,l,grid):(n,l) for n,l in jobs}
        data={}
        for job in as_completed(tasks):
            n,l=tasks[job]
            data[n,l]=job.result()
            atomic_json(out/f'{n}_{l}.json',data[n,l])
            print(n,l,'ok',flush=True)
    return [row for n in CASES for l in LEVELS for row in data[n,l]]


def dense_extension(out,workers):
    write(out/'midpoints.csv',sample(out,workers,MIDPOINTS))


def time_series(name):
    """Alternate the two forced ER branches, with independent cold calls."""
    from dataclasses import asdict
    from mv09b import REFERENCE
    from mv09c import solve
    from mv09d_design import TrialPair, TrialPoint
    from mv09e_sweep import GRID, point
    result=[]
    for j in GRID:
        solvers=('laplace','poisson')
        if (j+list(CASES).index(name))%2:
            solvers=solvers[::-1]
        for order,solver in enumerate(solvers):
            q=TrialPoint(**asdict(point(name,j)))
            r=solve(q,REFERENCE,solver,model_factory=TrialPair)
            if r['status']!='ok':
                raise ValueError(f'failed benchmark {name}/{solver}/{j}')
            result.append(dict(study=name,step=j,order=order,**r))
    print(name,'timed',flush=True)
    return result


def benchmark(out,workers):
    native(out)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        batches=list(pool.map(time_series,CASES))
    write(out/'benchmark.csv',[r for batch in batches for r in batch])


def live(out,workers,plan):
    from mv09f_policy import qualify
    out.mkdir(parents=True,exist_ok=True)
    data=sample(out,workers,PLANS[plan])
    rows=[qualify(n,plan,[r for r in data if r['study']==n])[0] for n in CASES]
    write(out/'runs.csv',data)
    write(out/'selection.csv',rows)
    for r in rows:
        print(r['study'],r['selected'],r['references'],'reference solves')
