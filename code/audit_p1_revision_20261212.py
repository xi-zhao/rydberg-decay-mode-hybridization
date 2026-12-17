#!/usr/bin/env python3
"""Post hoc PRA checks. Reuse PI blocks, frozen spectra and time traces.

Run with python3 -W error. By default verify the archived audit to numerical
tolerance. Pass --write to regenerate only data/revision_audit_2026-12-12.json.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, sparse
from scipy.linalg.lapack import zgecon

from biorthogonal_generator import generators
from coherence_fraction import Fraction, nearest_real_index

DATA = Path(__file__).resolve().parents[1] / 'data'
OUTPUT = DATA / 'revision_audit_2026-12-12.json'


def read(name):
    return json.loads((DATA / name).read_text())


def branch(size):
    """Real-axis effective eigenpairs and worst estimated pivot condition."""
    prefix = 'coherence_mechanism/fraction'
    roots = read(f'{prefix}_N{size}_q{size}.json')
    center = read(f'{prefix}_derivatives_N{size}.json')['z']
    grid = np.linspace(*roots['roots'], 9 if size == 24 else 5)
    model = Fraction(size, roots['detuning'])
    samples = []
    previous = None
    for z in sorted([*grid, center]):
        sigma = np.zeros_like(model.A[-1])
        conditions = {}
        for q in range(size, 0, -1):
            pivot = z*np.eye(len(model.A[q])) - model.A[q] - sigma
            lu, perm = linalg.lu_factor(pivot)
            reciprocal, info = zgecon(lu, np.linalg.norm(pivot, 1))
            if info or reciprocal <= 0:
                raise ArithmeticError((size, z, q))
            conditions[q] = 1/reciprocal
            response = linalg.lu_solve((lu, perm), model.down[q-1])
            sigma = np.einsum('ij,jk->ik', model.up[q-1], response)
        values, left, right = linalg.eig(model.A[0].real + 2*sigma.real, left=True)
        i = nearest_real_index(values, z)
        mu = values[i].real
        l, r = left[:, i], right[:, i]
        worst = max(conditions, key=conditions.get)
        row = dict(z=z, mu=mu, f=mu-z, separation=min(abs(np.delete(values, i)-mu)),
                   eigenvalue_condition=1/abs(np.vdot(l, r)),
                   max_pivot_condition_1_estimate=conditions[worst], worst_q=worst)
        if previous is not None:
            for key, vectors, last in zip(('left', 'right'), (left, right), previous):
                overlaps = abs(np.einsum('i,ij->j', last.conj(), vectors))
                if i != np.argmax(overlaps):
                    raise ArithmeticError(f'Branch mismatch at {size}, {z}')
                row[key+'_overlap'] = overlaps[i]
        if z == center:
            row['frozen_spectral_abscissa'] = max(values.real)
        previous = l.copy(), r.copy()
        samples.append(row)
    if max(abs(samples[j]['f']) for j in (0, -1)) > 1e-10 or any(
            s['f'] >= 0 for s in samples[1:-1]):
        raise ArithmeticError('Unexpected endpoint or interior residual')
    summary = dict(N=size, min_left=min(s['left_overlap'] for s in samples[1:]),
                   min_right=min(s['right_overlap'] for s in samples[1:]),
                   min_distance=min(s['separation'] for s in samples),
                   max_eig_cond=max(s['eigenvalue_condition'] for s in samples),
                   max_pivot_cond=max(s['max_pivot_condition_1_estimate'] for s in samples),
                   frozen_abscissa=max(s.get('frozen_spectral_abscissa', -np.inf) for s in samples))
    print('Branch', json.dumps(summary), flush=True)
    return dict(**summary, samples=samples)


def gap_curvature(size):
    """Differentiate both simple full eigenpairs at the stored crossing."""
    base = f'biorthogonal_audit/N{size}_float64_s17_t-0.76'
    row = read(base+'.json')
    L0, L1, _ = generators(size)
    L = L0 + row['detuning']*L1
    values, change = np.linalg.eig(row['H'])
    change = change[:, np.argsort(values)]
    with np.load(DATA / (base+'.npz')) as basis:
        R = np.einsum('ij,jk->ik', basis['R'], change)
        W = np.einsum('ij,jk->ik', basis['W'], np.linalg.inv(change).T)
    derivatives = []
    for lam, r, w in zip(sorted(values), R.T, W.T):
        slope = np.dot(w, L1 @ r)
        rhs = slope*r - L1 @ r
        operator = L - lam*sparse.eye(len(r))
        # Replace one dependent equation with a component normalization.
        j = np.argmax(abs(w))
        reduced = operator.tolil()
        reduced.rows[j] = [int(np.argmax(abs(r)))]
        reduced.data[j] = [1.]
        b = rhs.copy()
        b[j] = 0.
        dr = sparse.linalg.spsolve(reduced.tocsc(), b)
        dr -= r*np.dot(w, dr)
        residual = np.linalg.norm(operator @ dr - rhs)/np.linalg.norm(rhs)
        if residual > 1e-6:
            raise ArithmeticError((size, residual))
        derivatives.append(dict(slope=slope.real, curvature=2*np.dot(w, L1 @ dr).real,
                                relative_residual=residual))
    curvature = derivatives[1]['curvature'] - derivatives[0]['curvature']
    print('Splitting curvature', size, curvature, flush=True)
    return dict(N=size, splitting_curvature=curvature, modes=derivatives)


def profiles():
    rows = []
    for record in read('pra_spectral/modes_N32.json')['records']:
        p = abs(np.asarray(record['eigenmode_population_profiles']))
        fraction = p[:, :8].sum(axis=1)/p.sum(axis=1)
        np.testing.assert_allclose(fraction, [v['low_region_absolute_fraction']
                                   for v in record['eigenmode_population_location']])
        rows.append(dict(offset=record['offset'], fraction=fraction.tolist(),
                         high=np.array(record['residues'])[:, 0].tolist()))
    return rows


def signals(scan, tangent, fixed, t):
    w = scan['mixing_width']
    records = {row['offset']: row for row in scan['records']}
    center = records[0]
    pairs = []
    errors = []
    for h in (-w, w):
        row = records[h]
        modes = row['modes']
        X = np.exp(np.outer(t, modes['eigenvalues']))
        pair = np.einsum('ij,jk->ik', X, modes['residues'])
        np.testing.assert_allclose(pair, row['pair'], atol=1e-12)
        pairs.append(pair)
        actual = np.array(row['full']) - center['full']
        pred = h*np.array(tangent['first_derivative']) + h*h/2*np.array(tangent['second_derivative'])
        errors.append(np.linalg.norm(pred-actual, axis=0)/np.linalg.norm(actual, axis=0))
    D = np.array(records[w]['full']) - records[-w]['full']
    D2 = pairs[1] - pairs[0]
    da = np.array(records[w]['modes']['residues']) - records[-w]['modes']['residues']
    result = dict(N=scan['N'], crossing=scan['crossing'], width=w,
                  fixed_peak=max(abs(np.array(fixed['full'])[:, 0])))
    for j, name in enumerate(('coherence', 'high')):
        i = np.argmax(abs(D[:, j]))
        col = dict(residue_changes=da[:, j].tolist(), peak_time=t[i],
                   pair_to_full_l2=np.linalg.norm(D2[:, j])/np.linalg.norm(D[:, j]),
                   relative_tangent_errors=np.array(errors)[:, j].tolist())
        for key, series in [('D', D), ('D2', D2), ('D_rest', D-D2)]:
            col[key] = dict(max_abs=max(abs(series[:, j])), at_D_peak=series[i, j])
        result[name] = col
    Y = (np.array(center['full']) - center['meanfield_phase_ensemble'])[:, 0]
    X = np.exp(np.outer(t, center['modes']['eigenvalues']))
    for start in (0, 6):
        y, x = Y[t >= start], X[t >= start]
        b = np.linalg.lstsq(x, y, rcond=None)[0]
        result[f'fit_{start}_12'] = np.linalg.norm(y-np.einsum('ij,j->i', x, b))/np.linalg.norm(y)
    print('Signals', json.dumps(result), flush=True)
    peaks = []
    for h, row in records.items():
        values = dict(offset=h, detuning=row['detuning'], in_widths=h/w)
        for key in ('full', 'noninteracting', 'noninteracting_frozen_hartree'):
            s = np.array(row[key])[:, 0]
            values[key] = abs(s).max()
            if key == 'full':
                values['signed_peak'] = s[np.argmax(abs(s))]
        peaks.append(values)
        if h == 0 or values['full'] > values['noninteracting']:
            print('Peaks', json.dumps(values))
    return dict(**result, coherence_peaks=peaks)


def verify(a, b):
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError('Audit keys differ')
        for key in a:
            verify(a[key], b[key])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            verify(x, y)
    else:
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=1e-7)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = read('physical_effects/effects_2026-11-01.json')
    tangent = read('physical_effects/sensitivity_2026-11-01.json')
    tangents = {r['N']: r for r in tangent['records']}
    fixed = {r['N']: r for r in data['fixed_detuning_control']['records']}
    results = [signals(s, tangents[s['N']], fixed[s['N']], np.array(data['times']))
               for s in data['scans']]
    audit = dict(profiles_N32=profiles(), signals=results,
                 branches=[branch(n) for n in (24, 32, 40, 48)],
                 curvatures=[gap_curvature(n) for n in range(24, 57, 4)])
    content = json.dumps(audit, indent=2, allow_nan=False)
    if args.write:
        OUTPUT.write_text(content+'\n')
    else:
        verify(audit, read(OUTPUT.name))
    print('PASS', OUTPUT.name)


if __name__ == '__main__':
    main()
