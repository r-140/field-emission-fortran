"""Audit matched high-field runs and rebuild MV-08B.3 tables without a solver."""
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np

from mv08b import BASE, LAWS, ROOT, read, campaign
from mv08b_report import SCORED, SOLVERS, error, model_value, write
from mv08b2_report import check_pair, select
from mv08b3 import CAMPAIGNS, SWEEPS

NAMES=('FN','Planar MG','Curved MG','Energy resolved')
# Same illustrative screens as B.1/B.2. Changes are signed, not uncertainties.
LIMITS={k:(.01 if k=='first_ring_v_nm' else .05) for k in SCORED}
COMBINED=('mesh','groups','segments','launch_nm','soft_nm','rtol','max_step','tolerance')


def audit(rows,design):
    """Match the actual settings, not just the ID shared by both methods."""
    if len(rows)!=len(design):
        raise ValueError('incomplete or duplicated campaign')
    for j in design:
        r=select(rows,run_id=j['run_id'])
        expected={**j,**j['controls'], 'status':'expected'}
        check_pair(r,expected)
        for k in ('study','level','method'):
            if r[k]!=j[k]:
                raise ValueError('wrong '+k)
        if r['status']!='ok':
            continue
        for solver in SOLVERS:
            if any(model_value(r,solver,k) is None for k in SCORED):
                raise ValueError('invalid resolved '+solver+' observable')
        # Reconstruct the represented cap flux and optical second moment.
        w=np.array(json.loads(r['poisson_group_flux_profile']),float)
        radii=np.array(json.loads(r['poisson_impact_profile']),float)
        f=np.array(json.loads(r['poisson_cap_field_profile']),float)
        if (w.shape!=(int(r['groups']),) or w.shape!=radii.shape or not np.all(w>0)
                or f.shape!=(int(r['mesh']),) or not np.all(np.isfinite(f) & (f>0))):
            raise ValueError('invalid source or field profile')
        for metric,value in [('collected_na',w.sum()),('first_ring_v_nm',f[0]),
                             ('spot_rms_nm',np.sqrt(np.average(radii**2,weights=w)))]:
            if not math.isclose(value,float(r['poisson_'+metric]),rel_tol=1e-9):
                raise ValueError('profile mismatch '+metric)
        if r['method']=='gauss' and not 0<=float(r['max_moment_residual'])<=1e-10:
            raise ValueError('quadrature moment residual')


def screens(rows):
    """Every adjacent step must pass, including the coarse side of the sweep."""
    result=[]
    for law in LAWS:
        ref=select(rows,law=law,study='base')
        for key in SWEEPS:
            series=[r for r in rows if r['law']==law and r['study']==key]+[ref]
            series.sort(key=lambda r:float(r[key]))
            expected=sorted([*SWEEPS[key],getattr(BASE,key)]+([12] if key=='groups' else []))
            if [float(r[key]) for r in series]!=expected:
                raise ValueError('missing or duplicated '+key)
            for r in series:
                check_pair(r,ref,(key,))
                if r['method']!='gauss':
                    raise ValueError('mixed launch methods')
            for solver in SOLVERS:
                for m,limit in LIMITS.items():
                    values=[model_value(r,solver,m) for r in series]
                    changes=[error(b,a) for a,b in zip(values,values[1:])]
                    peak=None if None in changes else max(map(abs,changes))
                    status=('missing' if peak is None else
                            'within_screen' if peak<=limit else 'outside_screen')
                    result.append(dict(law=law,solver=solver,metric=m,control=key,
                        levels=expected,values=values,relative_steps=changes,
                        max_abs_change=peak,tolerance=limit,status=status))
    return result


def near_pole(r):
    # First-panel locations move with N. Also sample the same normalized
    # arc x=1/32 on all meshes by interpolation between panel midpoints.
    if r.get('poisson_status')!='ok':
        return None
    f=np.array(json.loads(r['poisson_cap_field_profile']))
    x=(np.arange(len(f))+.5)/len(f)
    if not x[0]<=1/32<=x[-1]:
        raise ValueError('no extrapolation outside the cap samples')
    return float(np.interp(1/32,x,f))


def quantities(r,solver):
    values={k:model_value(r,solver,k) for k in SCORED}
    # A_eff = I_total / J_first. With nA and nm² the conversion to A/m²
    # is 1e9. This density is derived, not an independent measurement.
    i,area=values['current_na'],values['area_nm2']
    values['first_density_a_m2']=None if not i or not area else 1e9*i/area
    if solver=='poisson':
        values['fixed_arc_field_v_nm']=near_pole(r)
    return values


def compare(r,ref,tag,allowed=()):
    check_pair(r,ref,allowed)
    result=[]
    for solver in SOLVERS:
        a,b=quantities(r,solver),quantities(ref,solver)
        for k in a:
            change=error(a[k],b[k])
            result.append(dict(law=r['law'],solver=solver,metric=k,comparison=tag,
                method=r['method'],reference_method=ref['method'],
                run_id=r['run_id'],reference_id=ref['run_id'],value=a[k],
                reference=b[k],signed_change=change,status='missing' if change is None else 'ok'))
    return result


def comparisons(adaptive,legacy):
    # Both source quadratures share identical base and combined controls.
    # A single change in G or N is also available for both.
    result=[]
    for law in LAWS:
        for rows in (adaptive,legacy):
            ref=select(rows,law=law,study='base')
            for r in rows:
                if r['law']!=law or r['study']=='base':
                    continue
                key=r['study']
                if key=='high_combined':
                    tag,allowed='combined',COMBINED
                else:
                    tag,allowed=key+'='+r[key],(key,)
                result.extend(compare(r,ref,tag,allowed))
        for r in legacy:
            if r['law']==law:
                a=select(adaptive,run_id=r['run_id'])
                result.extend(compare(a,r,'method_at_'+r['study']))
    return result


def draw(out,changes):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(11,7),layout='constrained')
    paths=['mesh=64','groups=12','combined']
    labels=['Mesh only','Rays only','Combined']
    colors=['#227768','#ce7935','#5f699b']
    for i,method in enumerate(('legacy','gauss')):
        for j,metric in enumerate(('first_ring_v_nm','current_na')):
            ax=axes[i,j]
            idx=np.arange(len(LAWS))
            for p,tag in enumerate(paths):
                delta=[select(changes,solver='poisson',law=law,metric=metric,
                              comparison=tag,method=method)['signed_change'] for law in LAWS]
                x=idx+(p-1)*.25
                ax.bar(x,[v*100 if v is not None else np.nan for v in delta],
                       width=.235,color=colors[p],label=labels[p])
                for xpos,v in zip(x,delta):
                    if v is None:
                        ax.text(xpos,0,'?',ha='center')
            ax.set_axisbelow(True)
            ax.grid(axis='y',alpha=.22)
            ax.axhline(0,color='#434951',lw=.8)
            if j==0:
                for y in (-1,1):
                    ax.axhline(y,color='#a13a3a',ls='--',lw=1)
            ax.set_xticks(idx,('FN','Planar MG','Curved MG','ER'))
            ax.set_ylabel('Change from own baseline (%)')
            ax.set_title(('Legacy' if i==0 else 'Adaptive')+' · '+
                         ('first-ring field' if j==0 else 'emitted current'))
    for j in (0,1):
        low,high=zip(*(a.get_ylim() for a in axes[:,j]))
        for a in axes[:,j]:
            a.set_ylim(min(low),max(high))
    axes[0,0].legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,.87),fontsize=8)
    fig.suptitle('Poisson at 79.28545 V, 80 nm gap    |    N = 32 → 64, G = 6 → 12')
    fig.savefig(out/'sensitivity.png',dpi=150)
    plt.close(fig)


def report(base,out):
    base,out=Path(base),Path(out)
    out.mkdir(parents=True,exist_ok=True)
    data={}
    for name,design in CAMPAIGNS.items():
        data[name]=read(base/name/'runs.csv')
        audit(data[name],design())
    old=read(ROOT/'experiments/mv08b/high/runs.csv')
    archived=[dict(r,method='legacy') for r in old if r['mesh']=='32']
    archived+=read(ROOT/'experiments/mv08b2/high/runs.csv')
    audit(archived,[dict(j,method='legacy') for j in campaign('high')])
    adaptive=data['independent']+data['extended']
    checks=screens(adaptive)
    changes=comparisons(adaptive,archived+data['legacy'])
    summary={k:dict(Counter(r['status'] for r in v)) for k,v in data.items()}
    summary['archived_legacy']=dict(Counter(r['status'] for r in archived))
    summary['screens']=dict(Counter(r['status'] for r in checks))
    write(out/'screens.csv',checks)
    write(out/'changes.csv',changes)
    draw(out,changes)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
