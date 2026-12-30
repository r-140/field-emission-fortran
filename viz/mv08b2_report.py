"""Rebuild MV-08B.2 diagnostics using run CSV files only."""
from pathlib import Path
import json
import math
from collections import Counter
import numpy as np

from mv08b import read, ROOT, LAWS, BASE
from mv08b_report import write, error, model_value, SOLVERS, SCORED

ARCHIVE=ROOT/'experiments/mv08b'
COLUMNS=tuple(BASE.__dict__)
OBSERVABLES=(*SCORED,'weighted_flight_fs')


def select(rows,**conditions):
    def match(row):
        return all((float(row[k])==v if isinstance(v,(int,float)) else row[k]==v)
                   for k,v in conditions.items())
    matches=[r for r in rows if match(r)]
    if len(matches)!=1:
        raise ValueError(f'expected one matching run {conditions}, found {len(matches)}')
    return matches[0]


def check_pair(a,b,allowed=()):
    for k in ('gap_nm','law','voltage_v','nominal_first_ring_v_nm',*COLUMNS):
        if k in allowed:
            continue
        if k=='law':
            ok=a[k]==b[k]
        else:
            ok=math.isclose(float(a[k]),float(b[k]),rel_tol=1.e-10)
        if not ok:
            raise ValueError('unmatched '+k)
    for r in (a,b):
        if r['status']=='ok' and any(float(r[k])!=v for k,v in (
                ('phi_ev',4.5),('radius_nm',4.),('height_nm',1600.))):
            raise ValueError('material or geometry mismatch')
        if r['status']=='ok' and (r['bias_condition']!='fixed_vacuum' or
                not math.isclose(float(r['vacuum_v']),float(r['voltage_v']),rel_tol=1e-10)):
            raise ValueError('not fixed vacuum')


def transitions(rows):
    results=[]
    for gap in (5,80):
        for law in LAWS:
            for field,levels in [('groups',(4,6,8)),('mesh',(24,32,48))]:
                triple=[select(rows,gap_nm=gap,law=law,mesh=n if field=='mesh' else 32,
                               groups=n if field=='groups' else 6) for n in levels]
                for a,b in zip(triple,triple[1:]):
                    check_pair(a,b,(field,))
                    if a['method']!=b['method']:
                        raise ValueError('launch method changed')
                for solver in SOLVERS:
                    for m in SCORED:
                        v=[model_value(r,solver,m) for r in triple]
                        e1,e2=error(v[1],v[0]),error(v[2],v[1])
                        tol=.01 if m=='first_ring_v_nm' else .05
                        ok=(None if None in (e1,e2) else max(abs(e1),abs(e2))<=tol)
                        results.append(dict(gap_nm=gap,law=law,solver=solver,metric=m,
                            control=field,coarse=v[0],base=v[1],fine=v[2],coarse_to_base=e1,
                            base_to_fine=e2,tolerance=tol,status='missing' if ok is None else
                            'within_screen' if ok else 'outside_screen'))
    return results


def compare(a,b,tag,allowed=()):
    check_pair(a,b,allowed)
    out=[]
    for solver in SOLVERS:
        for m in OBSERVABLES:
            va,vb=model_value(a,solver,m),model_value(b,solver,m)
            out.append(dict(gap_nm=a['gap_nm'],law=a['law'],voltage_v=a['voltage_v'],
                            comparison=tag,metric=m,solver=solver,candidate=va,reference=vb,
                            signed_difference=error(va,vb),candidate_status=a['status'],
                            reference_status=b['status']))
    return out


def draw(out,rows,original):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(10,6.6),layout='constrained')
    for ax,(gap,control) in zip(axes.flat,[(g,c) for g in (5,80) for c in ('groups','mesh')]):
        x=[4,6,8] if control=='groups' else [24,32,48]
        for data,tag,col,marker in [(original,'Legacy midpoint','#ba5025','s'),(rows,'Adaptive Gauss','#126d75','o')]:
            y=[]
            for n in x:
                r=select(data,law='energy_resolved',gap_nm=gap,mesh=n if control=='mesh' else 32,
                         groups=n if control=='groups' else 6,launch_nm=.16,soft_nm=.12)
                y.append(model_value(r,'poisson','spot_rms_nm') or np.nan)
            ax.plot(x,y,'-',marker=marker,label=tag,color=col)
        ax.set(xticks=x,xlabel='Trajectory count' if control=='groups' else 'Cap panels',
               ylabel='Spot RMS (nm)',title=f'{gap} nm gap')
        ax.grid(alpha=.22)
    axes[0,0].legend()
    fig.suptitle('Poisson + energy-resolved emission at nominal 8 V/nm')
    fig.savefig(out/'optics.png',dpi=150)
    plt.close(fig)


def audit_crossings(folder):
    """Check root and both endpoints against independently closed raw pairs."""
    rows=read(folder/'crossings.csv')
    levels=[(32,6)]
    if folder.name=='threshold-extended':
        levels.extend([(32,8),(48,6)])
    if len(rows)!=2*len(levels):
        raise ValueError('incomplete threshold grid')
    changes=[]
    for gap in (5,80):
        ref=select(rows,gap_nm=gap,mesh=32,groups=6)
        for n,g in levels:
            c=select(rows,gap_nm=gap,mesh=n,groups=g)
            raw=read(folder/f'{gap}-{n}-{g}.csv')
            if len(raw)!=int(c['solves']) or c['law']!='energy_resolved':
                raise ValueError('wrong threshold source')
            if c['status']!='bracket_verified':
                continue
            for r in raw:
                check_pair(r,raw[0],('voltage_v','nominal_first_ring_v_nm'))
                if (r['method']!='gauss' or r['law']!=c['law'] or r['status']!='ok'
                        or (int(r['gap_nm']),int(r['mesh']),int(r['groups']))!=(gap,n,g)
                        or float(r['tolerance'])!=5e-5):
                    raise ValueError('invalid crossing solve')
            values=[]
            for key,err in [('lo_v','lo_error'),('voltage_v','error'),('hi_v','hi_error')]:
                r=select(raw,voltage_v=float(c[key]))
                ratio=error(model_value(r,'laplace','current_na'),model_value(r,'poisson','current_na'))
                if ratio is None or abs(ratio-float(c[err]))>1e-9:
                    raise ValueError('incorrect current ratio')
                values.append(abs(ratio)-.05)
            if (not float(c['lo_v'])<float(c['voltage_v'])<float(c['hi_v'])
                    or float(c['tolerance'])!=.05 or values[0]*values[2]>0
                    or abs(values[1])>=1e-5):
                raise ValueError('invalid 5% bracket')
            shift=error(c['voltage_v'],ref['voltage_v']) if ref['status']=='bracket_verified' else None
            changes.append(dict(gap_nm=gap,mesh=n,groups=g,voltage_v=c['voltage_v'],
                                relative_to_base=shift,solves=len(raw)))
    return rows,changes


def report(base,out):
    base,out=Path(base),Path(out)
    out.mkdir(parents=True,exist_ok=True)
    inputs={k:read(base/k/'runs.csv') for k in ('optics','all-rings','controls','high')
            if (base/k/'runs.csv').exists()}
    for name,data in inputs.items():
        expected='legacy' if name in ('high','all-rings') else 'gauss'
        if any(r['method']!=expected for r in data):
            raise ValueError('wrong source quadrature for '+name)
    summary={k:dict(Counter(r['status'] for r in rows)) for k,rows in inputs.items()}
    for name in ('threshold','threshold-extended'):
        if (base/name/'crossings.csv').exists():
            roots,changes=audit_crossings(base/name)
            summary[name]=dict(Counter(r['status'] for r in roots))
            write(out/(name+'-changes.csv'),changes)
    if 'optics' in inputs:
        rows=inputs['optics']
        old=read(ARCHIVE/'qualification/runs.csv')
        pilot=read(ARCHIVE/'pilot/runs.csv')
        t=transitions(rows)
        write(out/'transitions.csv',t)
        summary['transition_screens']=dict(Counter(r['status'] for r in t))
        comparisons=[]
        for d in (5,80):
            for law in LAWS:
                a=select(rows,gap_nm=d,law=law,mesh=32,groups=6)
                b=select(pilot,gap_nm=d,law=law,study='base',nominal_first_ring_v_nm=8)
                comparisons.extend(compare(a,b,'adaptive_vs_legacy'))
                if law=='energy_resolved' and 'all-rings' in inputs:
                    ref=select(inputs['all-rings'],gap_nm=d,law=law,groups=32)
                    for n in (4,6,8):
                        test=select(rows,gap_nm=d,law=law,mesh=32,groups=n)
                        comparisons.extend(compare(test,ref,f'G{n}_vs_each_ring',('groups',)))
        for r in inputs.get('controls',[]):
            b=select(rows,gap_nm=int(r['gap_nm']),law=r['law'],mesh=32,groups=6)
            changed=[k for k in COLUMNS if float(r[k])!=float(b[k])]
            if len(changed)!=1 or changed[0] not in ('launch_nm','soft_nm'):
                raise ValueError('expected one launch/softening change')
            k=changed[0]
            comparisons.extend(compare(r,b,k+'='+r[k],(k,)))
        write(out/'comparisons.csv',comparisons)
        draw(out,rows,old)
    if 'high' in inputs:
        high=read(ARCHIVE/'high/runs.csv')
        changes=[]
        for law in LAWS:
            r=select(inputs['high'],law=law,mesh=64)
            check_pair(r,select(high,law=law,mesh=64))
            changes.extend(compare(r,select(high,law=law,mesh=32),'combined_64_vs_32',
                                   ('mesh','groups','segments','launch_nm','soft_nm','rtol','max_step','tolerance')))
        write(out/'high-changes.csv',changes)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
