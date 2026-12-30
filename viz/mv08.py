"""MV-08A: evidence-qualified validity atlas, not an automatic model selector."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ev03_reference import Q
from ev04c_supply import planar_supply
from ev06_planar import log_emission, solve_planar

ROOT = Path(__file__).resolve().parents[1]
TOLS = (.01, .05, .10, .20)
MODELS = ('LF', 'LM', 'PF', 'PM')
PATHS = (('LF', 'LM'), ('LM', 'PM'), ('LF', 'PF'), ('PF', 'PM'), ('LF', 'PM'))
MODEL_NAMES = dict(LF='laplace_fn', LM='laplace_planar_mg',
                   PF='poisson_fn', PM='poisson_planar_mg',
                   LE='laplace_energy_resolved', PE='poisson_energy_resolved')
UNITS = dict(current_density='A/m^2', current='nA', field='V/nm',
             first_ring_field='V/nm', area='nm^2', spot_rms='nm',
             axis_ratio='1', elasticity='1', differential_conductance='A/m^2/V',
             local_dj_df='A/m^2/(V/nm)', s50='nm', s90='nm', s99='nm',
             flight_time='s')


def finite(value):
    try:
        x = float(value)
        return x if np.isfinite(x) else None
    except (ValueError, TypeError):
        return None


def log_value(value):
    x = finite(value)
    return float(np.log(x)) if x is not None and x > 0 else None


def relative_error(a, b):
    """Signed fractional error, retaining underflow-safe logarithms."""
    if a is None or b is None:
        return None
    return float(np.expm1(a-b))


def screen(a, b, sa, sb, tolerance):
    """Empirical refinement envelope, explicitly not a certified error bound.

    sa and sb are observed absolute changes in log prediction. Missing
    refinement does not imply zero numerical uncertainty.
    """
    e = relative_error(a, b)
    if e is None:
        return 'not_evaluated'
    if sa is None or sb is None:
        return 'observed_pass_unqualified' if abs(e) <= tolerance else 'observed_fail_unqualified'
    lo, hi = np.expm1(np.array([a-b-sa-sb, a-b+sa+sb]))
    if lo >= -tolerance and hi <= tolerance:
        return 'within_refinement_screen'
    if lo > tolerance or hi < -tolerance:
        return 'outside_refinement_screen'
    return 'threshold_sensitive'


def cancellation(values, tolerance):
    a, b, c, d = (values.get(m) for m in MODELS)
    if any(v is None for v in (a, b, c, d)):
        return None
    return bool(abs(relative_error(a, d)) <= tolerance and (a-b)*(b-d) < 0
                and abs(relative_error(a, b)) > tolerance
                and abs(relative_error(b, d)) > tolerance)


def paths_status(statuses):
    """All four independent component comparisons AND the combined result."""
    if any(s in ('observed_fail_unqualified', 'outside_refinement_screen') for s in statuses):
        return 'reject_in_screen'
    if any(s in ('not_evaluated', 'threshold_sensitive') for s in statuses):
        return 'hold_incomplete_or_sensitive'
    return 'all_screen_pass_unqualified'


def write_table(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    if not fields:
        raise ValueError(f'empty table: {path}')
    def emit(f):
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f'{v:.12g}' if np.isfinite(v) else '')
                             if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})
    if path.suffix == '.gz':
        with path.open('wb') as raw:
            with gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding='utf-8', newline='') as f:
                    emit(f)
    else:
        with path.open('w', encoding='utf-8', newline='') as f:
            emit(f)


class Atlas:
    def __init__(self, source):
        self.source = source
        self.inputs = {}
        self.points = {}
        self.comparisons = []
        self.four = []

    def read(self, rel):
        path = self.source / rel
        self.inputs[rel] = hashlib.sha256(path.read_bytes()).hexdigest()
        op = gzip.open if path.suffix == '.gz' else open
        with op(path, 'rt', newline='') as f:
            return list(csv.DictReader(f))

    def point(self, pid, **meta):
        if pid in self.points:
            raise ValueError(f'duplicate point: {pid}')
        self.points[pid] = dict(point_id=pid, **meta)
        return pid

    def compare(self, pid, metric, candidate, reference, a, b, sa=None, sb=None,
                basis='not_quantified', scope='model_consistency_only'):
        if pid not in self.points or any(s is not None and (s < 0 or not np.isfinite(s)) for s in (sa, sb)):
            raise ValueError('invalid comparison metadata')
        if any(v is not None and not np.isfinite(v) for v in (a, b)):
            raise ValueError('nonfinite log prediction')
        row = dict(point_id=pid, metric=metric, unit=UNITS[metric],
                   candidate=candidate, reference=reference,
                   log_candidate=a, log_reference=b,
                   signed_error=relative_error(a, b),
                   candidate_log_change=sa, reference_log_change=sb,
                   sensitivity_basis=basis, reference_scope=scope)
        for t in TOLS:
            row[f'screen_{int(t*100)}pct'] = screen(a, b, sa, sb, t)
        self.comparisons.append(row)
        return row

    def four_models(self, pid, metric, values, sensitivities=None, basis='not_quantified'):
        sensitivities = sensitivities or {}
        row = dict(point_id=pid, metric=metric, unit=UNITS[metric])
        for m in MODELS:
            row[f'log_{m.lower()}'] = values.get(m)
        results = []
        for a,b in PATHS:
            result = self.compare(pid, metric, MODEL_NAMES[a], MODEL_NAMES[b],
                                  values.get(a), values.get(b),
                                  sensitivities.get(a), sensitivities.get(b), basis,
                                  'four_model_hierarchy_not_exact_physics')
            results.append(result)
            row[f'error_{a.lower()}_{b.lower()}'] = result['signed_error']
            for t in TOLS:
                key=f'{int(t*100)}pct'
                row[f'screen_{a.lower()}_{b.lower()}_{key}']=result['screen_'+key]
        if all(values.get(m) is not None for m in MODELS):
            row['log_interaction'] = (values['PM']-values['PF'])-(values['LM']-values['LF'])
        for t in TOLS:
            key = f'{int(t*100)}pct'
            row[f'cancellation_{key}'] = cancellation(values, t)
            row[f'joint_{key}'] = paths_status([r['screen_'+key] for r in results])
        self.four.append(row)

    def save(self, output):
        # No model recommendation is emitted from this atlas. Even a screen pass
        # must be checked against a validated reference and independent controls.
        metric_rows = defaultdict(dict)
        for r in self.four:
            if r['metric'] in metric_rows[r['point_id']]:
                raise ValueError('duplicate metric in four-model map')
            metric_rows[r['point_id']][r['metric']] = r
        keys = [(r['point_id'],r['metric'],r['candidate'],r['reference']) for r in self.comparisons]
        if len(set(keys)) != len(keys):
            raise ValueError('duplicate comparison')
        decisions = []
        for pid, rows in metric_rows.items():
            meta = self.points[pid]
            required = ('current_density','field','elasticity','differential_conductance') if meta['geometry']=='planar_diode' else (
                'current','first_ring_field','elasticity','area','spot_rms')
            row = dict(point_id=pid, required_metrics=';'.join(required),
                       observed_metrics=';'.join(m for m in required
                        if m in rows and all(rows[m][f'log_{k.lower()}'] is not None for k in MODELS)),
                       reference_domain=meta['evidence'], automatic_selection='disabled_MV08')
            for t in TOLS:
                key=f'{int(t*100)}pct'
                # Separate candidate paths expose why the combined shortcut is
                # rejected; LM or PF may agree even when LF is unacceptable.
                for a,b in PATHS:
                    name=f'{a.lower()}_{b.lower()}'
                    statuses=[rows[m].get(f'screen_{name}_{key}','not_evaluated')
                              if m in rows else 'not_evaluated' for m in required]
                    row[f'joint_{name}_{key}']=paths_status(statuses)
                st=[rows[m]['joint_'+key] if m in rows else 'hold_incomplete_or_sensitive' for m in required]
                row['joint_'+key]=('reject_in_screen' if 'reject_in_screen' in st else
                    'hold_incomplete_or_sensitive' if 'hold_incomplete_or_sensitive' in st else
                    'all_screen_pass_unqualified')
            decisions.append(row)
        write_table(output/'points.csv.gz', list(self.points.values()))
        write_table(output/'comparisons.csv.gz', self.comparisons)
        write_table(output/'four-models.csv.gz', self.four)
        write_table(output/'joint-screen.csv.gz', decisions)
        summary=dict(points=len(self.points),comparisons=len(self.comparisons),
                     four_model_metric_rows=len(self.four),four_model_points=len(decisions),
                     campaigns=dict(Counter(r['campaign'] for r in self.points.values())),
                     joint_5pct=dict(Counter(r['joint_5pct'] for r in decisions)),
                     recommended_shortcuts=0,source_sha256=self.inputs)
        (output/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')
        return summary


def local_predictions(field, phi, order):
    sup=planar_supply(field,phi,order=order)
    # The FN and planar MG branches use the project's existing cold local laws;
    # PE here is simply the nonlinear energy integral with Kemble transmission.
    return np.array([log_emission(field,phi,'fn'),log_emission(field,phi,'planar_mg'),
                     sup.log_mg+np.log(sup.ratios[3])]),sup.tail_bound


def derivatives(fun, x, h):
    # Central logarithmic derivative d ln J / d ln x, dimensionless.
    return (fun(x*np.exp(h))-fun(x*np.exp(-h)))/(2*h)


def local_map(atlas):
    for i,r in enumerate(atlas.read('ev04c/planar.csv')):
        f,phi=map(float,(r['field_v_nm'],r['phi_ev']))
        pid=atlas.point(f'local:{i}',campaign='local_planar',geometry='planar_SN',
                        material=r['material'],phi_ev=phi,field_v_nm=f,
                        bias_condition='fixed_local_field',source='ev04c/planar.csv + direct local laws',
                        evidence='semiclassical_supply_reference')
        coarse,_=local_predictions(f,phi,32)
        fine,tail=local_predictions(f,phi,64)
        # Keep both derivative samples under the SN suppression limit.
        h=min(1e-3,.2*np.log(phi*phi/(4*Q*f)))
        a=derivatives(lambda x:local_predictions(x,phi,32)[0],f,h)
        b=derivatives(lambda x:local_predictions(x,phi,64)[0],f,h/2)
        atlas.points[pid]['energy_tail_relative_bound']=tail
        # Verify the archived reference against the new direct evaluation.
        old=float(r['log_mg_a_m2'])+np.log(float(r['ratio_nonlinear_kemble']))
        if abs(old-fine[2])>3e-5:
            raise ValueError(f'local reference archive mismatch: {pid}')
        for m,co,fi in [('current_density',coarse,fine),('elasticity',np.log(a),np.log(b)),
                        ('local_dj_df',coarse+np.log(a)-np.log(f),fine+np.log(b)-np.log(f))]:
            for j,name in enumerate(('fn','planar_mg')):
                atlas.compare(pid,m,name,'energy_resolved_planar',float(fi[j]),float(fi[2]),
                              None if m=='current_density' else float(abs(fi[j]-co[j])),
                              float(abs(fi[2]-co[2])),
                              'energy_order_32_64_and_derivative_step_change',
                              'same_planar_SN_barrier_for_MG_and_ER_FN_triangular')


def planar_grid(atlas):
    for i,r in enumerate(atlas.read('mv07/samples.csv.gz')):
        f=float(r['field_v_nm'])
        pid=atlas.point(f'planar:{i}',campaign='planar_grid',geometry='planar_diode',
                        material=r['material'],phi_ev=r['phi_ev'],gap_nm=r['gap_nm'],
                        field_v_nm=f,voltage_v=r['voltage_v'],bias_condition='fixed_vacuum',
                        transport=r['mode'],source='mv07/samples.csv.gz',
                        evidence=('classical_planar_reference_grid' if r['mode']=='classical'
                                  else 'ideal_relativistic_not_device_validated'))
        atlas.four_models(pid,'current_density',{m:float(r['log_'+m.lower()]) for m in MODELS})
        atlas.four_models(pid,'field',dict(LF=log_value(f),LM=log_value(f),
                            PF=log_value(f*float(r['theta_fn'])),PM=log_value(f*float(r['theta_mg']))))
        # A slope is not inferred by differentiating a coarse scan.
        for metric in ('elasticity','differential_conductance'):
            atlas.four_models(pid,metric,{})


def planar_roots(atlas):
    roots=atlas.read('mv07/roots.csv')
    by={(r['material'],r['gap_nm'],r['root_index']):r for r in roots}
    for i,r in enumerate(atlas.read('mv07cd/planar-diagnostics.csv')):
        f,v=map(float,(r['field_v_nm'],r['voltage_v']))
        other=by[(r['material'],r['gap_nm'],r['root_index'])]
        if not np.isclose(v,float(other['voltage_v']),rtol=1e-8,atol=0):
            raise ValueError('unmatched root bias')
        pid=atlas.point(f'root:{i}',campaign='ideal_planar_roots',geometry='planar_diode',
                        material=r['material'],phi_ev=r['phi_ev'],gap_nm=r['gap_nm'],
                        field_v_nm=f,voltage_v=v,bias_condition='fixed_vacuum',
                        transport='relativistic_ideal',source='mv07cd/planar-diagnostics.csv + mv07/roots.csv',
                        evidence='ideal_relativistic_not_device_validated',
                        combined_log_ratio_refinement_change=r['g_numerical_change'])
        current={m:float(r['log_'+m.lower()]) for m in MODELS}
        atlas.four_models(pid,'current_density',current)
        atlas.compare(pid,'current_density','poisson_planar_mg','poisson_energy_resolved',
                      current['PM'],float(other['log_p_energy_resolved']),
                      scope='ideal_relativistic_semiclassical_reference')
        atlas.compare(pid,'current_density','laplace_fn','poisson_energy_resolved',
                      current['LF'],float(other['log_p_energy_resolved']),
                      scope='ideal_relativistic_semiclassical_reference')
        atlas.four_models(pid,'field',dict(LF=log_value(f),LM=log_value(f),
                            PF=log_value(f*float(r['theta_fn'])),PM=log_value(f*float(r['theta_mg']))))
        for metric,prefix in [('elasticity','eta_'),('differential_conductance','dj_'),('flight_time','flight_')]:
            suffix={'elasticity':'','differential_conductance':'_a_m2_v','flight_time':'_s'}[metric]
            values={m:log_value(r[prefix+m.lower()+suffix]) for m in MODELS}
            # Archived absolute elasticity step/order differences only qualify
            # this derivative; do not treat them as J or field error bounds.
            sens={m:float(r['eta_'+m.lower()+'_numerical_change'])/float(r['eta_'+m.lower()])
                  for m in MODELS} if metric=='elasticity' else {}
            atlas.four_models(pid,metric,values,sens,'step_order_sensitivity' if sens else 'not_quantified')


def control_predictions(v,gap,phi,order):
    field=v/gap
    def emission(f,p,law):
        if law!='energy_resolved':
            return log_emission(f,p,law)
        if f<=0:
            return -np.inf
        sup=planar_supply(f,p,order=order)
        return sup.log_mg+np.log(sup.ratios[3])
    logs=[]; fields=[]
    for law in ('fn','planar_mg','energy_resolved'):
        # Resolve the classical Poisson branch separately with each law,
        # including the full energy integral in the charge closure.
        data=solve_planar(v,gap,phi,law,emission_fn=emission)
        logs.extend([data['log_laplace'],data['log_poisson']])
        fields.extend([np.log(field),np.log(field*data['theta'])])
    return np.array(logs),np.array(fields)


def classical_controls(atlas):
    # Derived from the MV-06/EV-04C material set, not new fitted constants.
    materials={r['material']:float(r['phi_ev']) for r in atlas.points.values() if r['campaign']=='local_planar'}
    for name,phi in materials.items():
        for gap in (5.,80.,500.,4000.):
            for f in (1.,3.,5.,7.,8.):
                v=gap*f
                if v>5000 or f>=phi*phi/(4*Q):
                    continue
                pid=atlas.point(f'control:{name}:{gap:g}:{f:g}',campaign='classical_ER_control',
                                geometry='planar_diode',material=name,phi_ev=phi,gap_nm=gap,
                                field_v_nm=f,voltage_v=v,bias_condition='fixed_vacuum',transport='classical',
                                source='direct ev06_planar + ev04c_supply',evidence='classical_semiclassical_reference_control')
                c,fc=control_predictions(v,gap,phi,32)
                b,fb=control_predictions(v,gap,phi,64)
                a=derivatives(lambda x:control_predictions(x,gap,phi,32)[0],v,1e-3)
                e=derivatives(lambda x:control_predictions(x,gap,phi,64)[0],v,5e-4)
                ms=('LF','PF','LM','PM','LE','PE')
                for metric,co,fi in [('current_density',c,b),('field',fc,fb),
                        ('elasticity',np.log(a),np.log(e)),
                        ('differential_conductance',c+np.log(a)-np.log(v),b+np.log(e)-np.log(v))]:
                    values=dict(zip(ms,map(float,fi)))
                    sens=dict(zip(ms,map(float,abs(fi-co))))
                    # Changing the supply quadrature does not refine the FN/MG
                    # current or field calculation, nor the electrostatics.
                    if metric in ('current_density','field'):
                        sens={m:sens[m] for m in ('LE','PE')}
                    basis='energy_order_32_64_and_derivative_step_change'
                    atlas.four_models(pid,metric,values,sens,basis)
                    for left,right in [('LM','LE'),('PM','PE'),('LE','PE'),('LF','PE'),('PF','PE')]:
                        atlas.compare(pid,metric,MODEL_NAMES[left],MODEL_NAMES[right],values[left],values[right],
                                      sens.get(left),sens.get(right),basis,'classical_semiclassical_reference_control')


def tip_map(atlas):
    # Inherited Li-type W tip geometry and uniform 4.50 eV work function:
    # MV-06B README and archived runs; not newly fitted material data.
    rows=atlas.read('mv06/tip-pairs.csv')+atlas.read('mv07cd/new-tip-runs.csv')
    by=defaultdict(dict)
    for r in rows:
        k=tuple(float(r[x]) for x in ('gap_nm','nominal_first_ring_v_nm','mesh'))
        if r['law'] in by[k]:
            raise ValueError(f'duplicate tip law {k}')
        by[k][r['law']]=r
    metrics=dict(current=('laplace_na','poisson_na'),
                 first_ring_field=('laplace_first_ring_v_nm','field_v_nm'),
                 area=('laplace_effective_area_nm2','poisson_effective_area_nm2'),
                 spot_rms=('laplace_spot_rms_nm','poisson_spot_rms_nm'))
    def matched(pair):
        if set(pair)!= {'fn','planar_mg'}:
            raise ValueError('incomplete tip law pair')
        a,b=pair['fn'],pair['planar_mg']
        controls=('gap_nm','mesh','groups','segments','launch_nm','soft_nm','rtol',
                  'max_step','tolerance','voltage_v','phi_ev')
        if any(not np.isclose(float(a[k]),float(b[k]),rtol=1e-10,atol=0) for k in controls):
            raise ValueError('mismatched tip controls')
        return a,b
    def values(pair,columns):
        a,b=matched(pair)
        l,p=columns
        return {m:log_value(r.get(c)) if r['status']=='ok' else None
                for m,r,c in [('LF',a,l),('LM',b,l),('PF',a,p),('PM',b,p)]}
    for (gap,f,mesh),pair in sorted(by.items()):
        a,b=matched(pair)
        pid=atlas.point(f'tip:{gap:g}:{f:g}:{mesh:g}',campaign='rounded_tip_four',
                       geometry='rounded_tip',material='W_Li',phi_ev=a['phi_ev'],
                       radius_nm=4,height_nm=1600,gap_nm=gap,mesh=mesh,field_v_nm=f,
                       field_definition='base_nominal_first_ring',voltage_v=a['voltage_v'],
                       bias_condition='fixed_vacuum',source='mv06/tip-pairs.csv or mv07cd/new-tip-runs.csv',
                       evidence='stationary_pilot_curvature_not_qualified',
                       launch_nm=a['launch_nm'],soft_nm=a['soft_nm'],groups=a['groups'],segments=a['segments'])
        alt=by.get((gap,f,64 if mesh==32 else 32))
        if alt and not np.isclose(float(a['voltage_v']),float(alt['fn']['voltage_v']),rtol=1e-10,atol=0):
            raise ValueError('tip refinement changed voltage')
        for metric,columns in metrics.items():
            val=values(pair,columns)
            sens={}
            if alt:
                other=values(alt,columns)
                sens={m:abs(val[m]-other[m]) for m in MODELS if val[m] is not None and other[m] is not None}
            atlas.four_models(pid,metric,val,sens,'combined_grid_launch_trajectory_softening' if sens else 'not_quantified')
        atlas.four_models(pid,'elasticity',{})
    for i,r in enumerate(atlas.read('mv07cd/tip-cancellation.csv')):
        if r['status']=='resolved':
            continue
        key=(float(r['gap_nm']),float(r['nominal_first_ring_v_nm']),float(r['mesh']))
        if key in by:
            continue
        pid=atlas.point(f'tip:unresolved:{i}',campaign='rounded_tip_four',geometry='rounded_tip',
                        material='W_Li',phi_ev=4.5,radius_nm=4,height_nm=1600,
                        gap_nm=key[0],field_v_nm=key[1],mesh=key[2],
                        voltage_v=r['voltage_v'],bias_condition='fixed_vacuum',
                        source='mv07cd/tip-cancellation.csv',evidence='incomplete_reference_campaign')
        for metric in (*metrics,'elasticity'):
            atlas.four_models(pid,metric,{})


def curved_archive(atlas):
    # EV-04C uses representative uniform W 4.50 eV (Li-type assumption).
    for i,r in enumerate(atlas.read('ev04c/sphere.csv')):
        pid=atlas.point(f'sphere:{i}',campaign='isolated_curved_barrier',geometry='isolated_sphere',
                        material='W_Li',phi_ev=r['phi_ev'],radius_nm=r['radius_nm'],
                        field_v_nm=r['field_v_nm'],bias_condition='fixed_local_field',
                        source='ev04c/sphere.csv',evidence='curved_semiclassical_reference_not_exact_transmission',
                        energy_tail_relative_bound=r.get('tail_bound_relative'))
        a=finite(r.get('log_mg_a_m2')) if r['status']=='ok' else None
        ratio=log_value(r.get('ratio_nonlinear_kemble'))
        b=a+ratio if a is not None and ratio is not None else None
        atlas.compare(pid,'current_density','curved_mg','energy_resolved_curved',a,b)
        atlas.compare(pid,'elasticity','curved_mg','energy_resolved_curved',None,None)
    rows=atlas.read('ev04c/nanogap.csv')
    by={(r['gap_nm'],r['target_na'],r['mesh']):r for r in rows}
    for i,r in enumerate(rows):
        pid=atlas.point(f'curved_gap:{i}',campaign='curved_nanogap_empty',geometry='rounded_tip',
                        material='W_Li',phi_ev=4.5,radius_nm=4,height_nm=1600,
                        gap_nm=r['gap_nm'],mesh=r['mesh'],voltage_v=r['voltage_v'],
                        target_label_na=r['target_na'],bias_condition='fixed_vacuum',
                        source='ev04c/nanogap.csv',evidence='curved_cap_with_fixed_planar_MG_flank',
                        energy_tail_relative_bound=r.get('tail_bound_relative'))
        alt=by.get((r['gap_nm'],r['target_na'],'128' if r['mesh']=='64' else '64'))
        if alt and not np.isclose(float(r['voltage_v']),float(alt['voltage_v']),rtol=1e-10,atol=0):
            raise ValueError('curved nanogap refinement changed voltage')
        def val(rec,k):
            return log_value(rec.get(k)) if rec and rec['status']=='ok' else None
        a,b=val(r,'mg_na'),val(r,'nonlinear_kemble_na')
        c,d=val(alt,'mg_na'),val(alt,'nonlinear_kemble_na')
        atlas.compare(pid,'current','laplace_curved_mg','laplace_energy_resolved_curved',a,b,
                      abs(a-c) if a is not None and c is not None else None,
                      abs(b-d) if b is not None and d is not None else None,'mesh_pair_only',
                      'same_curved_cap_fixed_planar_MG_flank')


def terminal_archive(atlas):
    # The EV-06D archive inherits the same uniform W 4.50 eV tip model.
    by=defaultdict(dict)
    for i,r in enumerate(atlas.read('mv06/archived-axis.csv')):
        k=(r['gap_nm'],r['terminal_v'],r['target_label_na'])
        if r['law'] in by[k]:
            raise ValueError('duplicate archived terminal case')
        by[k][r['law']]=r
    for i,(k,pair) in enumerate(by.items()):
        if set(pair)!= {'planar_mg','curved_mg','energy_resolved'}:
            raise ValueError('incomplete terminal archive')
        evidence={r['qualification'] for r in pair.values()}
        pid=atlas.point(f'terminal:{i}',campaign='axis_terminal',geometry='rounded_tip',
                        material='W_Li',phi_ev=4.5,radius_nm=4,height_nm=1600,gap_nm=k[0],
                        voltage_v=k[1],target_label_na=k[2],bias_condition='fixed_terminal_with_circuit',
                        source='mv06/archived-axis.csv (EV06D)',
                        evidence=';'.join(sorted(evidence)))
        vals={}
        for law,r in pair.items():
            a,b=(log_value(r.get(x)) if r['status']=='ok' else None for x in ('laplace_na','poisson_na'))
            vals['laplace_'+law]=a;vals['poisson_'+law]=b
            atlas.compare(pid,'current','laplace_'+law,'poisson_'+law,a,b,
                          scope='matched_terminal_'+r['qualification'])
        for solver in ('laplace','poisson'):
            for a,b in [('planar_mg','curved_mg'),('curved_mg','energy_resolved'),('planar_mg','energy_resolved')]:
                x,y=solver+'_'+a,solver+'_'+b
                atlas.compare(pid,'current',x,y,vals[x],vals[y],scope='matched_terminal_model_hierarchy')
    for i,r in enumerate(atlas.read('mv06/archived-3d.csv')):
        pid=atlas.point(f'3d_terminal:{i}',campaign='patchy_terminal',geometry='3d_patchy_tip',
                        gap_nm=r['gap_nm'],voltage_v=r['terminal_v'],case=r['case'],
                        bias_condition='fixed_terminal_with_circuit',source='mv06/archived-3d.csv (EV07L)',
                        evidence=r['qualification'],centroid_displacement_nm=r['centroid_shift_nm'])
        for metric,cols in [('current',('laplace_na','poisson_na')),
                            ('spot_rms',('laplace_spot_rms_nm','poisson_spot_rms_nm')),
                            ('axis_ratio',('laplace_axis_ratio','poisson_axis_ratio'))]:
            atlas.compare(pid,metric,'laplace_energy_resolved','poisson_energy_resolved',
                          *[log_value(r[c]) for c in cols],scope='matched_terminal_patchy_geometry')


def geometry_archive(atlas):
    # MV04/05 are fixed Laplace field comparisons, not Poisson benchmarks.
    # Uniform W 4.55 eV, R=100 nm: inherited from MV04/05 and src/materials.f90.
    by=defaultdict(dict)
    for r in atlas.read('mv05/grid.csv'):
        k=(r['geometry'],r['target'],int(r['cells']),int(r['n']))
        if r['law'] in by[k]:
            raise ValueError('duplicate MV05 law')
        by[k][r['law']]=r
    configs=sorted({k[:2] for k in by})
    for i,(geometry,target) in enumerate(configs):
        keys=[k for k in by if k[:2]==(geometry,target)]
        k=max(keys,key=lambda z:(z[2],z[3]))
        pair=by[k]
        other=[z for z in keys if z[2]==k[2] and z[3]<k[3]]
        prev=by[max(other,key=lambda z:z[3])] if other else {}
        if set(pair)!= {'FN','MG'}:
            raise ValueError('incomplete MV05 pair')
        if not np.isclose(float(pair['FN']['pole_v_nm']),float(pair['MG']['pole_v_nm']),rtol=1e-10):
            raise ValueError('unmatched pole fields')
        pid=atlas.point(f'geometry:{i}',campaign='geometry_empty',geometry=geometry,
                        material='W',phi_ev=4.55,radius_nm=100,field_v_nm=pair['FN']['pole_v_nm'],
                        mesh=k[2],rings_per_band=k[3],target_peak_field_label=target,
                        bias_condition='matched_laplace_solution',source='mv05/grid.csv',
                        evidence='no_Poisson_reference')
        for metric,c in [('current','current_a'),('area','area_nm2'),('s50','s50_nm'),
                         ('s90','s90_nm'),('s99','s99_nm')]:
            factor=1e9 if metric=='current' else 1.
            a,b=[log_value(float(pair[l][c])*factor) for l in ('FN','MG')]
            p,q=[log_value(float(prev[l][c])*factor) if l in prev else None for l in ('FN','MG')]
            atlas.compare(pid,metric,'laplace_fn','laplace_planar_mg',a,b,
                          abs(a-p) if p is not None else None,abs(b-q) if q is not None else None,
                          'ring_quadrature_only','fixed_laplace_geometry_comparison')


def intervals(atlas,output):
    # Retain exact previously refined crossings; no interpolation of tip or
    # local slope samples, and no implication that a current window passes all metrics.
    records=[]
    for source,kind in [('mv06/planar-intervals.csv','same_law_planar'),
                        ('mv07/intervals.csv','combined_current_only'),
                        ('ev04c/boundaries.csv','local_MG_vs_ER_current')]:
        for r in atlas.read(source):
            local=kind=='local_MG_vs_ER_current'
            records.append(dict(source=source,comparison_kind=kind,
                tolerance_fraction=float(r['tolerance_pct'])/100 if local else float(r['tolerance']),
                coordinate='field_v_nm' if local else 'voltage_v',
                lo=r['field_lo_v_nm'] if local else r['voltage_lo_v'],
                hi=r['field_hi_v_nm'] if local else r['voltage_hi_v'],
                window_status=('pass' if r['passes']=='True' else 'fail') if local else r['status'],
                **r))
    write_table(output/'crossing-intervals.csv',records)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=ROOT/'experiments')
    parser.add_argument('--output',type=Path,default=ROOT/'build/mv08')
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    atlas=Atlas(args.source)
    for stage in (local_map,planar_grid,planar_roots,classical_controls,tip_map,
                  curved_archive,terminal_archive,geometry_archive):
        stage(atlas)
        print(f'{stage.__name__}: {len(atlas.points)} points',flush=True)
    intervals(atlas,args.output)
    summary=atlas.save(args.output)
    print(json.dumps({k:v for k,v in summary.items() if k!='source_sha256'},indent=2))


if __name__=='__main__':
    main()
