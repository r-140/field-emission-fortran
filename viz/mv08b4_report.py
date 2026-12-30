"""Rebuild the joint screens from B.4 and explicitly matched B.1–B.3 rows."""
from collections import Counter
import json
import math
from pathlib import Path

from mv08b import ROOT, BASE, LAWS, read, campaign
from mv08b_report import SOLVERS, SCORED, model_value, write
from mv08b2 import jobs_for
from mv08b2_report import select, check_pair
from mv08b3 import CAMPAIGNS
from mv08b3_report import audit, LIMITS
from mv08b4 import joint_jobs
from mv08b4_materials import material_jobs
from mv08b4_planar import PLANAR, reference

EXP=ROOT/'experiments'


def load_cases(base):
    rows=[]
    for method in ('gauss','legacy'):
        new=read(base/method/'runs.csv')
        audit(new,joint_jobs(method))
        rows.extend(new)
    for group,fn in CAMPAIGNS.items():
        old=read(EXP/'mv08b3'/group/'runs.csv')
        audit(old,fn())
        rows.extend(r for r in old if r['study']=='base' or
                    (r['study']=='mesh' and int(r['mesh'])==64) or
                    (r['study']=='groups' and int(r['groups']) in (8,12)))
    pilot=[dict(r,method='legacy') for r in read(EXP/'mv08b/high/runs.csv') if r['study']=='base']
    audit(pilot,[dict(j,method='legacy') for j in campaign('high') if j['study']=='base'])
    rows.extend(pilot)
    if len(rows)!=40:
        raise ValueError('incomplete high-field grid')
    # B.2 used a different voltage. Keep its uniform-W pilot separate.
    old=read(EXP/'mv08b2/optics/runs.csv')
    audit(old,jobs_for('optics'))
    metals=[dict(r,metal='W_Li') for r in old if r['mesh']=='32' and r['groups']=='6']
    fresh=read(base/'metals/runs.csv')+read(base/'gap20/runs.csv')
    design=material_jobs()+material_jobs(True)
    if len(fresh)!=len(design):
        raise ValueError('incomplete material grid')
    for j in design:
        r=select(fresh,run_id=j['run_id'])
        # B.2 check_pair assumes W. Compare explicit material metadata here.
        for k in ('metal','law','method','study'):
            if r[k]!=j[k]:
                raise ValueError('wrong material case '+k)
        controls={**j['controls'],'phi_ev':j['phi_ev'],'gap_nm':j['gap_nm'],
                  'voltage_v':j['voltage_v'],'nominal_first_ring_v_nm':8,
                  'radius_nm':4,'height_nm':1600}
        if r['status']=='ok':
            controls['vacuum_v']=j['voltage_v']
            if r['bias_condition']!='fixed_vacuum' or not 0<=float(r['max_moment_residual'])<=1e-10:
                raise ValueError('invalid fixed-bias case')
        for k,v in controls.items():
            if not math.isclose(float(r[k]),v,rel_tol=1e-10):
                raise ValueError('unmatched '+k)
    return rows,metals+fresh


def joint(rows):
    results=[]
    for method in ('legacy','gauss'):
        for law in LAWS:
            def at(n,g):
                return select(rows,method=method,law=law,mesh=n,groups=g)
            corners=[at(32,6),at(64,6),at(32,12),at(64,12)]
            extra=[at(32,8),at(64,8)] if method=='gauss' else []
            for r in corners+extra:
                check_pair(r,corners[0],('mesh','groups'))
            for solver in SOLVERS:
                for m in SCORED:
                    v=[model_value(r,solver,m) for r in corners+extra]
                    item=dict(method=method,law=law,solver=solver,metric=m,
                              tolerance=LIMITS[m],base=v[0],mesh_only=v[1],
                              groups_only=v[2],both=v[3],status='missing')
                    if None not in v:
                        a,b,c,d=v[:4]
                        # Compare each edge and the joint step. The mixed ratio
                        # is zero when the two one-factor ratios multiply exactly.
                        steps=[b/a-1,c/a-1,d/c-1,d/b-1,d/a-1]
                        item.update(mesh_g6=steps[0],groups_n32=steps[1],
                                    mesh_g12=steps[2],groups_n64=steps[3],
                                    diagonal=steps[4],interaction=(d/b)/(c/a)-1)
                        if extra:
                            # G=8 can reveal a reversal hidden by the endpoints.
                            u,w=v[4:]
                            item.update(n32_6_8=u/a-1,n32_8_12=c/u-1,n64_6_8=w/b-1,
                                        n64_8_12=d/w-1,mesh_g8=w/u-1)
                            steps.extend([u/a-1,c/u-1,w/b-1,d/w-1,w/u-1])
                        peak=max(map(abs,steps))
                        item.update(max_abs_step=peak,status='within_screen' if peak<=LIMITS[m]
                                    else 'outside_screen')
                    results.append(item)
    return results


def materials(rows):
    output=[]
    for r in rows:
        l,p=[model_value(r,s,'current_na') for s in SOLVERS]
        output.append(dict(metal=r['metal'],phi_ev=r['phi_ev'],gap_nm=r['gap_nm'],
            voltage_v=r['voltage_v'],law=r['law'],laplace_na=l,poisson_na=p,
            relative_error=l/p-1 if l and p else None,status=r['status']))
    return output


def cap_checks(base,exe,outdir=None):
    high,metal=load_cases(base)
    selected=[r for r in high+metal if r['law'] in PLANAR[:2] and r['status']=='ok']
    lines=[]
    for r in selected:
        f=json.loads(r['poisson_cap_field_profile'])
        if len(f)!=int(r['mesh']):
            raise ValueError('invalid cap profile')
        lines.append(f"{PLANAR.index(r['law'])+1} {r['phi_ev']} {r['voltage_v']} {r['gap_nm']} {len(f)}\n"
                     +' '.join(map(str,f))+'\n')
    out=[]
    for r,(ft,) in zip(selected,reference(exe,lines)):
        current=float(r['poisson_collected_na'])
        out.append(dict(run_id=r['run_id'],method=r['method'],metal=r.get('metal','W_Li'),
            gap_nm=r['gap_nm'],law=r['law'],mesh=r['mesh'],groups=r['groups'],
            python_na=current,fortran_na=ft,relative_error=ft/current-1))
    write((outdir or base)/'cap_check.csv',out)


def reference_errors(base,cases):
    caps=read(base/'cap_check.csv')
    selected=[r for r in cases if r['law'] in PLANAR[:2] and r['status']=='ok']
    if len(caps)!=len(selected):
        raise ValueError('incomplete cap check')
    for r in selected:
        c=select(caps,run_id=r['run_id'],method=r['method'])
        if not math.isclose(float(c['python_na']),float(r['poisson_collected_na']),rel_tol=1e-10):
            raise ValueError('unmatched cap current')
        if abs(float(c['fortran_na'])/float(c['python_na'])-1)>1e-8:
            raise ValueError('Fortran cap check failed')
    points=read(base/'planar.csv')
    slopes=read(base/'slopes.csv')
    roots=read(base/'thresholds.csv')
    def peak(data,*fields):
        v=[abs(float(r[k])) for r in data for k in fields]
        if not v or not all(map(math.isfinite,v)):
            raise ValueError('invalid comparison')
        return max(v)
    for root in roots:
        if root['status']=='no_sampled_crossing':
            continue
        if root['status']!='verified':
            raise ValueError('unverified root')
        for lo,center,hi in [('error_lo','error_root','error_hi'),('ft_lo','ft_root','ft_hi')]:
            if (float(root[lo])-.05)*(float(root[hi])-.05)>=0 or abs(float(root[center])-.05)>1e-6:
                raise ValueError('invalid 5% bracket')
    return dict(cap_checks=len(caps),max_cap_relative=peak(caps,'relative_error'),
                planar_points=len(points),max_planar_relative=peak(points,'rel_l','rel_p'),
                max_absolute_theta=peak(points,'delta_theta'),slope_pairs=len(slopes),
                max_relative_slope=peak(slopes,'ft_vs_python'),
                crossings=dict(Counter(r['status'] for r in roots)))


def draw(out,checks,table):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    import numpy as np
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    xs=np.arange(4)
    for i,method in enumerate(('legacy','gauss')):
        vals=[select(checks,method=method,law=k,metric='first_ring_v_nm',
                     solver='poisson')['max_abs_step'] for k in LAWS]
        ax.bar(xs+(i-.5)*.37,[100*v if v is not None else np.nan for v in vals],.36,
               color=('#b75626','#137773')[i],label=('Legacy','Adaptive')[i])
    ax.axhline(1,ls='--',color='#6d343b',label='1% criterion')
    ax.set(xticks=xs,xticklabels=['FN','Planar MG','Curved MG','ER'],
           title='High field · 80 nm gap',ylabel='Largest first-ring field change (%)')
    ax.legend(fontsize=9)
    for tag,label,color in [('W_Li','W 4.50','#235d85'),('W','W 4.55','#157759'),
                            ('Mo','Mo 4.60','#bd632c'),('Pt','Pt 5.65','#755c9b')]:
        vals=[select(table,metal=tag,gap_nm=d,law='energy_resolved')['relative_error']
              for d in (5,20,80)]
        bx.plot([5,20,80],[100*v if v is not None else np.nan for v in vals],
                'o-',color=color,label=label+' eV')
    bx.axhline(5,ls='--',color='#6d343b')
    bx.set_xscale('log')
    bx.set_xticks([5,20,80],['5','20','80'])
    bx.minorticks_off()
    bx.set(title='ER · nominal first-ring field 8 V/nm',
           xlabel='Gap (nm)',ylabel='Laplace current excess over Poisson (%)')
    bx.legend(fontsize=9,loc='upper left',bbox_to_anchor=(0.,.93))
    for a in (ax,bx):
        a.set_axisbelow(True)
        a.grid(axis='y',alpha=.2)
    fig.savefig(out/'comparison.png',dpi=150)
    plt.close(fig)


def report(base,out):
    base,out=Path(base),Path(out)
    out.mkdir(parents=True,exist_ok=True)
    high,metal=load_cases(base)
    checks=joint(high)
    table=materials(metal)
    refs=reference_errors(base,high+metal)
    summary=dict(high_field=dict(Counter(r['status'] for r in high)),
                 materials=dict(Counter(r['status'] for r in metal)),reference=refs)
    for method in ('gauss','legacy'):
        summary[method]=dict(Counter(r['status'] for r in checks if r['method']==method))
    write(out/'joint.csv',checks)
    write(out/'materials.csv',table)
    draw(out,checks,table)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
