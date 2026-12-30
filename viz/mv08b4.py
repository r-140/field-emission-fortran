"""MV-08B.4 matched high-field N × G refinement, fixed transport controls."""
from dataclasses import replace
from mv08b import BASE, LAWS, ROOT, make_job
from mv08b2 import run

OUT=ROOT/'build/mv08b4'
ARCHIVE=ROOT/'experiments/mv08b4'


def joint_jobs(method):
    # Same fixed N=32 vacuum bias as B.3. Only N and G may change.
    groups=(12,8) if method=='gauss' else (12,)
    return [dict(make_job(80,13.,law,replace(BASE,mesh=64,groups=g),
                          study='joint_ng',level='fine'),method=method)
            for g in groups for law in LAWS]


def main():
    import argparse
    from pathlib import Path
    from mv08b4_materials import metals
    from mv08b4_planar import build_reference, planar
    from mv08b4_report import cap_checks, report
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=('report','reference','all','gauss','legacy',
                                               'metals','gap20','planar'),default='report')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=OUT)
    a=parser.parse_args()
    if a.workers<1:
        parser.error('workers must be positive')
    name,out=a.campaign,a.output
    if name=='report':
        report(ARCHIVE,out/'archive-report')
        return
    if name in ('reference','planar','all'):
        exe=build_reference(out)
        planar(out,exe)
    if name=='reference':
        # Reuse the archived tip profiles without writing into experiments.
        cap_checks(ARCHIVE,exe,out)
        return
    for method in ('gauss','legacy'):
        if name in (method,'all'):
            run(joint_jobs(method),out/method,a.workers)
    for tag in ('metals','gap20'):
        if name in (tag,'all'):
            metals(out/tag,a.workers,tag=='gap20')
    if name=='all':
        cap_checks(out,exe)
        report(out,out)


if __name__=='__main__':
    main()
