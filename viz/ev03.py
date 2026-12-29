"""EV-03: one-factor geometry sensitivity on the EV-01 current-crossing voltages."""
import argparse
import csv
from dataclasses import dataclass, replace
from pathlib import Path
import subprocess

import numpy as np
from ev02 import GAPS, MESHES
from ev02_field import field
from ev03_reference import PHI, Q

LEVELS = (2, 10, 50)
LAWS = ('FN', 'MG')


@dataclass(frozen=True)
class Geometry:
    name: str = 'baseline'
    radius: float = 4.
    height: float = 1600.
    arc_deg: float = 135.
    slope: float = .22

    def kwargs(self):
        return dict(radius=self.radius, height=self.height,
                    theta=np.deg2rad(self.arc_deg), flank_slope=self.slope)


BASE = Geometry()
# These are sensitivity scenarios, not measured error bars or fitted dimensions.
CASES = (BASE, *(replace(BASE, name=f'R{r}', radius=float(r)) for r in (3, 5, 6, 8, 12, 16)),
         replace(BASE, name='arc120', arc_deg=120.), replace(BASE, name='arc150', arc_deg=150.),
         replace(BASE, name='slope015', slope=.15), replace(BASE, name='slope030', slope=.30),
         replace(BASE, name='H800', height=800.), replace(BASE, name='H3200', height=3200.))


def crossings(path):
    groups = {}
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            gap = int(row['gap_nm'])
            v = np.array([float(row[f'v_at_{level}na']) for level in LEVELS])
            if gap not in GAPS or gap in groups or not np.all(np.isfinite(v)) or v[0] <= 0 or np.any(np.diff(v) <= 0):
                raise ValueError(f'Invalid crossings for gap {gap}')
            groups[gap] = v
    if set(groups) != set(GAPS):
        raise ValueError('Expected all eight EV-01 gaps')
    return {g: groups[g] for g in GAPS}


def solve_cases(groups, out, engine):
    """Reuse EV-02's BEM and the same Fortran surface integrator without fitting."""
    blocks, predictions, peaks, failures = {}, {}, {}, {}
    key = 0
    panels, results = out/'panels.txt', out/'predictions.txt'
    with panels.open('w') as stream:
        for config in CASES:
            print(f'EV-03: solving {config.name}', flush=True)
            for gap, volts in groups.items():
                # EV-02's first integer is an opaque batch key passed through by Fortran.
                # Use a unique key for each geometry/gap; n identifies the mesh.
                key += 1
                for n in MESHES:
                    identity = (config.name, gap, n)
                    try:
                        # Keep the near-neck panel spacing proportional to R; this
                        # is numerical clustering, not another physical parameter.
                        normal, area = field(gap, n, **config.kwargs(), flank_spacing=config.radius/4)
                    except (ValueError, np.linalg.LinAlgError) as exc:
                        # A failed electrostatic solve is not an emission-law result.
                        print(f'EV-03: {config.name}, gap {gap}, mesh {n}: {exc}', flush=True)
                        peaks[identity] = np.nan
                        predictions[identity] = np.full((2,len(volts)),np.nan)
                        failures[identity] = str(exc)
                        continue
                    blocks[key,n] = (config.name, gap, volts)
                    peaks[identity] = normal.max()
                    print(key, len(area), len(volts), file=stream)
                    np.savetxt(stream, np.column_stack((normal, area)))
                    np.savetxt(stream, volts)
                    if engine == 'reference':
                        from ev03_reference import currents
                        predictions[config.name, gap, n] = np.array([currents(v, normal, area) for v in volts]).T
    if engine == 'fortran':
        subprocess.run(['fpm', 'run', '--profile', 'release', '--example', 'ev02', '--',
                        str(panels.resolve()), str(results.resolve())], check=True)
        data = np.loadtxt(results, ndmin=2)
        if data.shape != (len(blocks)*len(LEVELS), 5):
            raise ValueError('Unexpected prediction file shape')
        for (key,n), (name, gap, volts) in blocks.items():
            rows = data[(data[:, 0] == key) & (data[:, 1] == 3*n)]
            if not np.array_equal(rows[:, 2], volts):
                raise ValueError(f'Voltage alignment failed for {name}, {gap}, {n}')
            predictions[name, gap, n] = rows[:, 3:5].T
    return predictions, peaks, failures


def status(fine, coarse, fine_peak, coarse_peak, volts):
    if not (np.isfinite(fine_peak) and np.isfinite(coarse_peak)):
        return 'field_solver_failure'
    if 4*Q*volts*max(fine_peak,coarse_peak)/PHI**2 >= 1:
        return 'invalid_domain'
    if not (np.isfinite(fine) and np.isfinite(coarse) and fine > 0 and coarse > 0):
        return 'unresolved'
    return 'ok'


def comparisons(groups, predictions, peaks, engine, failures=None):
    failures = {} if failures is None else failures
    for config in CASES:
        for gap, volts in groups.items():
            for law_index, law in enumerate(LAWS):
                fine = predictions[config.name, gap, 128][law_index]
                coarse = predictions[config.name, gap, 64][law_index]
                baseline = predictions[BASE.name, gap, 128][law_index]
                for i, (level, v) in enumerate(zip(LEVELS, volts)):
                    peak = peaks[config.name, gap, 128]
                    coarse_peak = peaks[config.name, gap, 64]
                    state = status(fine[i], coarse[i], peak, coarse_peak, v)
                    yield dict(engine=engine, case=config.name, radius_nm=config.radius, height_nm=config.height,
                               arc_deg=config.arc_deg, flank_slope=config.slope, flank_spacing_nm=config.radius/4, gap_nm=gap, law=law,
                               target_na=level, voltage_v=v, peak_field_v_nm=v*peak,
                               scaled_field=4*Q*v*peak/PHI**2,
                               coarse_scaled_field=4*Q*v*coarse_peak/PHI**2,
                               peak_mesh_pct=100*abs(coarse_peak/peak-1) if np.isfinite(peak) and peak>0 else np.nan,
                               field_ratio=peak/peaks[BASE.name, gap, 128],
                               current_na=fine[i], coarse_na=coarse[i], status=state,
                               fine_field_failure=failures.get((config.name,gap,128),''),
                               coarse_field_failure=failures.get((config.name,gap,64),''),
                               ratio=fine[i]/level if state == 'ok' else np.nan,
                               ratio_to_baseline=fine[i]/baseline[i] if state == 'ok' and np.isfinite(baseline[i]) and baseline[i]>0 else np.nan,
                               mesh_pct=100*abs(coarse[i]/fine[i]-1) if state == 'ok' else np.nan)


def summarize(rows):
    for config in CASES:
        for law in LAWS:
            for level in (*LEVELS, 'all'):
                selected = [r for r in rows if r['case']==config.name and r['law']==law and (level=='all' or r['target_na']==level)]
                valid = [r for r in selected if r['status']=='ok']
                ratios = np.array([r['ratio'] for r in valid])
                yield dict(engine=selected[0]['engine'], case=config.name, law=law, target_na=level,
                           count=len(valid), expected=len(selected), invalid_domain=sum(r['status']=='invalid_domain' for r in selected),
                           field_solver_failure=sum(r['status']=='field_solver_failure' for r in selected),
                           unresolved=sum(r['status']=='unresolved' for r in selected),
                           mesh_fail=sum(r['mesh_pct']>5 or r['peak_mesh_pct']>1 for r in valid),
                           median_ratio=np.median(ratios) if len(valid) else np.nan,
                           rms_decades=np.sqrt(np.mean(np.log10(ratios)**2)) if len(valid) else np.nan,
                           median_field_ratio=np.median([r['field_ratio'] for r in valid]) if len(valid) else np.nan,
                           peak_mesh_max_pct=max((r['peak_mesh_pct'] for r in valid), default=np.nan),
                           mesh_max_pct=max((r['mesh_pct'] for r in valid), default=np.nan))


def write_csv(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f'{v:.10g}' if np.isfinite(v) else '') if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})


def plot(rows, summary, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True, layout='constrained')
    for ax, law in zip(axes, LAWS):
        for gap in GAPS:
            data = sorted((r for r in rows if r['law']==law and r['gap_nm']==gap and r['target_na']==10
                           and (r['case']=='baseline' or r['case'].startswith('R'))), key=lambda r:r['radius_nm'])
            ax.plot([r['radius_nm'] for r in data], [r['ratio'] for r in data], 'o-', label=f'{gap} nm')
        ax.axhline(1, color='black', ls='--', lw=1, label='Agreement')
        ax.axvline(4, color='0.5', ls=':', lw=1, label='Reported radius')
        ax.set(yscale='log', title=law, xlabel='Apex radius (nm)')
        ax.grid(alpha=.22)
    axes[0].set_ylabel('Predicted current / 10 nA at EV-01 crossing voltage')
    axes[1].legend(ncol=2, fontsize=8, frameon=False)
    fig.suptitle('EV-03 / Radius sensitivity at fixed height, bias and gap', weight='bold')
    fig.savefig(out/'radius.png', dpi=160)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(12, 5.5), layout='constrained')
    for k, law in enumerate(LAWS):
        data = [r for r in summary if r['law']==law and r['target_na']=='all']
        for j,r in enumerate(data):
            marker = 'o' if r['count']==r['expected'] else 'x'
            ax.plot(j+(k-.5)*.24, r['median_ratio'], marker=marker, linestyle='none',
                    color=('#bd5019','#007570')[k], label=law if j==0 else None)
            if r['count']!=r['expected'] and np.isfinite(r['median_ratio']):
                ax.annotate(f"{r['count']}/{r['expected']}", (j+(k-.5)*.24,r['median_ratio']), xytext=(3,5),
                            textcoords='offset points', fontsize=8)
    ax.axhline(1, color='black', ls='--', lw=1, label='Agreement')
    ax.set(yscale='log', ylabel='Median predicted / target current', title='All 24 crossing points (2, 10, 50 nA)')
    ax.set_xticks(range(len(CASES)), [c.name for c in CASES], rotation=30, ha='right')
    ax.grid(axis='y', alpha=.22)
    ax.legend(frameon=False, ncol=3)
    fig.savefig(out/'sensitivity.png', dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--crossings', type=Path, default=Path('experiments/ev01/summary.csv'))
    parser.add_argument('--output', type=Path, default=Path('build/ev03'))
    parser.add_argument('--engine', choices=('fortran','reference'), default='fortran',
                        help='Use unchanged EV-02 Fortran integrator (default) or independent Python quadrature check')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    groups = crossings(args.crossings)
    predictions, peaks, failures = solve_cases(groups, args.output, args.engine)
    rows = list(comparisons(groups, predictions, peaks, args.engine, failures))
    summary = list(summarize(rows))
    write_csv(args.output/'comparison.csv', rows)
    write_csv(args.output/'summary.csv', summary)
    plot(rows, summary, args.output)


if __name__ == '__main__':
    main()
