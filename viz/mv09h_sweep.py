"""Fresh MV-09H intervals and an interleaved validation grid."""
from concurrent.futures import ProcessPoolExecutor, as_completed

from mv08b import ROOT, atomic_json
from mv08b_report import write
from mv09a import native
from mv09b import Point, REFERENCE
from mv09e_sweep import LEVELS, forced
from mv09f_sweep import support
from mv09g_sweep import H, TIGHT

OUT=ROOT/'build/mv09h'
ARCHIVE=ROOT/'experiments/mv09h'
# Fixed before the run. As in MV-09G, the inputs are radius (nm),
# gap (nm), material and nominal vacuum first-ring field (V/nm).
CASES={
    'W':(Point(5.65,36.5,'W',8.33),H,.15),
    'Cu':(Point(4.70,23.5,'Cu',7.95),H,.10),
    'Mo':(Point(3.55,15.5,'Mo',7.84),H,.05),
    'Pt':(Point(4.15,14.5,'Pt',8.72),H,.10),
}
ENDS=(-4,4)
INTERLEAVED=tuple(j/2 for j in range(-7,8,2))
CENTERS=tuple(j/2 for j in range(-8,9))
PLANS={'ends':ENDS,'center_high':(0,4),'high':(4,),'dense':CENTERS}
TIGHT_CASES={n:(p,h/2,t) for n,(p,h,t) in CASES.items()}
TIGHT_CENTERS=tuple(int(2*j) for j in CENTERS)
TIGHT_GRID=support(TIGHT_CENTERS)


def compute(name,level,grid):
    if level=='tight':
        return forced(name,level,grid,cases=TIGHT_CASES,levels={'tight':TIGHT},laws=(REFERENCE,))
    return forced(name,level,grid,cases=CASES)


def sweep(out,workers,pilot=False):
    native(out)
    tasks=[]
    levels=('fine','standard') if pilot else ('tight','fine','standard')
    for level in levels:
        grid=TIGHT_GRID if level=='tight' else support(ENDS if pilot else CENTERS)
        for name in CASES:
            chunks=(len(grid)+5)//6
            for i in range(chunks):
                tasks.append((name,level,grid[i::chunks]))
    data=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs={pool.submit(compute,*task):i for i,task in enumerate(tasks)}
        for job in as_completed(jobs):
            i=jobs[job]
            rows=job.result()
            atomic_json(out/f'block_{i:02}.json',rows)
            data.extend(rows)
            print(i,tasks[i],'ok',flush=True)
    data.sort(key=lambda r:(r['study'],r['level'],r['step'],r['law']))
    if pilot:
        from mv09h_report import pilot_choices
        write(out/'pilot.csv',data)
        rows=pilot_choices(data)
        write(out/'choices.csv',rows)
        for row in rows:
            print(row['study'],row['selected'])
        return
    for filename,tight in [('stencils',False),('controls',True)]:
        write(out/(filename+'.csv'),[r for r in data if (r['level']=='tight')==tight])
