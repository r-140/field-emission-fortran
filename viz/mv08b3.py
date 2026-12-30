"""MV-08B.3 independent high-field sensitivities for the Li-type W pilot."""
import argparse
from dataclasses import replace
from pathlib import Path

from mv08b import ROOT, BASE, LAWS, make_job
from mv08b2 import run, jobs_for

OUT=ROOT/'build/mv08b3'
ARCHIVE=ROOT/'experiments/mv08b3'
# Each pair brackets the inherited N=32, G=6 reference at fixed voltage.
SWEEPS={'mesh':(24,64),'groups':(4,8),'segments':(8,16),
        'launch_nm':(.08,.20),'soft_nm':(.06,.16)}
TIGHT={'groups':12,'rtol':5e-8,'max_step':.08,'tolerance':1e-4}


def jobs():
    designs=[('base',BASE,'base')]
    for key,levels in SWEEPS.items():
        for level,x in zip(('low','high'),levels):
            designs.append((key,replace(BASE,**{key:x}),level))
    return [dict(make_job(80,13.,law,c,study=key,level=level),method='gauss')
            for key,c,level in designs for law in LAWS]


def extra_jobs():
    # Match the entire archived B.2 high-field control vector. Separately
    # refine G and each numerical solver setting with other controls frozen.
    extra=[dict(j,method='gauss') for j in jobs_for('high')]
    for key,value in TIGHT.items():
        for law in LAWS:
            c=replace(BASE,**{key:value})
            extra.append(dict(make_job(80,13.,law,c,study=key,level='refined'),method='gauss'))
    return extra


def legacy_jobs():
    # Match the two separate refinement paths, keeping the old central rays.
    return [dict(j,method='legacy') for j in jobs()+extra_jobs()
            if (j['study']=='mesh' and j['controls']['mesh']==64)
            or (j['study']=='groups' and j['controls']['groups']==12)]


CAMPAIGNS={'independent':jobs,'extended':extra_jobs,'legacy':legacy_jobs}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',choices=['report','all',*CAMPAIGNS],default='report')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=OUT)
    a=parser.parse_args()
    if a.workers<1:
        parser.error('workers must be positive')
    from mv08b3_report import report
    if a.campaign=='report':
        report(ARCHIVE,a.output/'archive-report')
        return
    for name,design in CAMPAIGNS.items():
        if a.campaign in ('all',name):
            run(design(),a.output/name,a.workers)
    if a.campaign=='all':
        report(a.output,a.output)


if __name__=='__main__':
    main()
