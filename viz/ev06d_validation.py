"""Complete the matched EV-06D reference grid without duplicating 10 nA rows."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import os

import numpy as np

from ev02 import GAPS
from ev03 import write_csv
from ev05_curve import LAWS
from ev06d import ROOT,run_job,summary,plot,FIELDS
from ev06d_native import build


def numeric_rows(path):
    with path.open() as f:
        rows=list(csv.DictReader(f))
    integers={'gap_nm','mesh','groups','segments','iterations'}
    strings={'resolution','law','status','fixed_path_status','backend'}
    return [{k:(v if k in strings else int(v) if k in integers else float(v) if v else np.nan)
             for k,v in row.items()} for row in rows]


def jobs(part):
    if part in ('refinement','all'):
        # First priority: matched combined refinement at the extreme gaps.
        yield from ((g,128,24,32,.08,.06,'refined',(10,50),5e-8) for g in (5,80))
    if part in ('base','all'):
        yield from ((g,64,12,16,.16,.12,'base',(2,50),1e-7) for g in GAPS)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--part',choices=('all','base','refinement'),default='all')
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--native',action='store_true',help='Opt in to the validated C/AGM ring evaluator')
    p.add_argument('--output',type=Path,default=Path('build/ev06d-validation'))
    args=p.parse_args()
    if args.workers<1:p.error('workers must be positive')
    out=args.output;out.mkdir(parents=True,exist_ok=True)
    if args.native:
        os.environ['EV06D_NATIVE']=str(build(out/'ring-field.so'))
    backend='native_agm' if os.environ.get('EV06D_NATIVE') else 'scipy'
    rows=numeric_rows(ROOT/'experiments/ev06d/nanogap.csv')
    for row in rows:row['backend']='scipy'
    # Existing immutable 10 nA reference, and any completed jobs in this output.
    key=lambda r:(r['resolution'],r['gap_nm'],r['target_na'],r['law'])
    current={key(r):r for r in rows}
    saved=out/'nanogap.csv'
    if saved.exists():
        for r in numeric_rows(saved):
            current[key(r)]=r
    pending=[j for j in jobs(args.part) if not all(
        (j[6],j[0],t,law) in current for t in j[7] for law in LAWS)]
    def record(data):
        for r in data:
            r['backend']=backend
            current[key(r)]=r
        rows=sorted(current.values(),key=lambda r:(r['resolution'],r['gap_nm'],r['target_na'],LAWS.index(r['law'])))
        write_csv(saved,rows)
        summary(rows,out)
        plot(rows,out)
    if args.workers==1:
        for j in pending:record(run_job(j))
    elif pending:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for future in as_completed([pool.submit(run_job,j) for j in pending]):
                record(future.result())
    record([])


if __name__=='__main__':
    main()
