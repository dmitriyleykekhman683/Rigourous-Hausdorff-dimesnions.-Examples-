"""Construct and verify a disk system for f(z)=z*z-1.

Python standard library only. All certificate decisions use integers and
fractions.Fraction; floating point is used only for descriptive output.
Run: python verify_basilica_disks.py
"""
from collections import Counter

if not __debug__:
    raise RuntimeError('Run without -O or -OO: exact geometry checks require assertions')

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import csv
import json

PRECISION = 96
SCALE = 1 << PRECISION
DEN = 64
GRID = 1 << 16
H = F(1, DEN)
Q = F(1, GRID)


def sqrt_point(x):
    assert x >= 0
    n, d = x.numerator, x.denominator
    k = isqrt(n * SCALE * SCALE // d)
    lo = F(k, SCALE)
    hi = lo if k*k*d == n*SCALE*SCALE else F(k+1, SCALE)
    assert lo*lo <= x <= hi*hi
    return lo, hi


def sqrt_interval(x):
    assert 0 <= x[0] <= x[1]
    return sqrt_point(x[0])[0], sqrt_point(x[1])[1]


def square_interval(x):
    lo, hi = x
    assert lo <= hi
    return (F(0) if lo <= 0 <= hi else min(lo*lo, hi*hi),
            max(lo*lo, hi*hi))


def root_box(site):
    m, n = site
    x = F(m+DEN, DEN)
    norm = sqrt_point(F((m+DEN)**2+n*n, DEN*DEN))
    re = sqrt_interval((max(F(0), (norm[0]+x)/2), (norm[1]+x)/2))
    im = sqrt_interval((max(F(0), (norm[0]-x)/2), (norm[1]-x)/2))
    if n < 0:
        im = -im[1], -im[0]
    return re, im, norm


def nearest_coordinate(x):
    mid = (x[0]+x[1])/2
    y = DEN*mid + F(1, 2)
    k = y.numerator // y.denominator
    # Strictly inside one rounding cell: no tie or ambiguous decision.
    assert F(2*k-1, 2*DEN) < x[0] <= x[1] < F(2*k+1, 2*DEN)
    return k


def root_error(re, im, target):
    xr = re[0]-F(target[0], DEN), re[1]-F(target[0], DEN)
    xi = im[0]-F(target[1], DEN), im[1]-F(target[1], DEN)
    ar, ai = square_interval(xr), square_interval(xi)
    return sqrt_interval((ar[0]+ai[0], ar[1]+ai[1]))


def ceil_fraction(x):
    return -((-x.numerator)//x.denominator)


def displacement_interval(distance, radius):
    assert radius < distance[0]
    a = sqrt_interval(distance)
    b = sqrt_interval((distance[0]-radius, distance[1]-radius))
    # Rationalized formula avoids subtracting nearly equal square roots.
    return radius/(a[1]+b[1]), radius/(a[0]+b[0])


def main():
    out = Path(__file__).resolve().parent
    s5 = sqrt_point(F(5))
    beta = (1+s5[0])/2, (1+s5[1])/2
    seed = nearest_coordinate(beta), 0
    assert seed == (104, 0)

    sites = [seed]
    index = {seed: 0}
    generations = [0]
    targets, distances, errors = [], [], []
    for i, site in enumerate(sites):
        re, im, d = root_box(site)
        p = nearest_coordinate(re), nearest_coordinate(im)
        pair = p, (-p[0], -p[1])
        for target in pair:
            if target not in index:
                index[target] = len(sites)
                sites.append(target)
                generations.append(generations[i]+1)
        targets.append(tuple(index[target] for target in pair))
        distances.append(d)
        # Negation preserves the rounding error for the other branch.
        errors.append(root_error(re, im, p))
    assert len(sites) == 1510
    assert all((-m, -n) in index and (m, -n) in index for m, n in sites)
    assert min((m+DEN)**2+n*n for m, n in sites) == 181

    radii = [H]*len(sites)
    changed_passes = 0
    increments = []
    for iteration in range(10000):
        new = radii.copy()
        for i, pair in enumerate(targets):
            delta = displacement_interval(distances[i], radii[i])
            lo, hi = errors[i][0]+delta[0], errors[i][1]+delta[1]
            # Round a rigorous rational UPPER bound; an exact expression
            # may itself be on the grid, so do not infer its exact ceiling.
            chi = ceil_fraction(hi/Q)
            required = Q*(1+chi)
            for j in pair:
                new[j] = max(new[j], required)
        if new == radii:
            break
        increments.append(max(new[i]-radii[i] for i in range(len(sites))))
        changed_passes += 1
        radii = new
    else:
        raise AssertionError('Radius construction did not stabilize')

    # Independently check the finished system; no inference from convergence.
    critical_clearance = F(1)
    inclusion_margin = F(1)
    max_u = F(0)
    for i, pair in enumerate(targets):
        assert radii[i] < distances[i][0]
        critical_clearance = min(critical_clearance, distances[i][0]-radii[i])
        max_u = max(max_u, radii[i]/distances[i][0])
        delta = displacement_interval(distances[i], radii[i])
        for j in pair:
            margin = radii[j]-errors[i][1]-delta[1]
            assert margin >= Q
            inclusion_margin = min(inclusion_margin, margin)
    beta_error = max(abs(beta[0]-F(13, 8)), abs(beta[1]-F(13, 8)))
    assert beta_error < radii[0]
    assert critical_clearance > F(1879, 10000)
    assert max_u < F(127, 1000)
    assert min(radii) == H
    assert max(radii) == F(779, 16384)

    with (out/'basilica_disks.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['i', 'm', 'n', 'radius_numerator_over_65536',
                         'j_plus', 'j_minus', 'generation'])
        for i, (m, n) in enumerate(sites):
            writer.writerow([i, m, n, int(radii[i]*GRID), *targets[i], generations[i]])

    counts = [Counter(generations)[i] for i in range(max(generations)+1)]
    summary = {
        'map': 'z^2-1', 'lattice_denominator': DEN,
        'radius_grid_denominator': GRID, 'root_precision_bits': PRECISION,
        'disk_count': len(sites), 'branch_count': 2*len(sites),
        'seed_lattice_site': seed, 'generation_counts': counts,
        'radius_passes_with_changes': changed_passes,
        'final_no_change_pass': changed_passes+1,
        'minimum_radius_exact': str(min(radii)),
        'maximum_radius_exact': str(max(radii)),
        'r0_exact': str(radii[0]),
        'minimum_center_distance_squared_exact': '181/4096',
        'critical_clearance_verified_lower_bound': '1879/10000',
        'inclusion_margin_verified_lower_bound': '1/65536',
        'maximum_u_verified_upper_bound': '127/1000',
        'minimum_inclusion_margin_approx': float(inclusion_margin),
        'minimum_critical_clearance_approx': float(critical_clearance),
        'maximum_u_approx': float(max_u),
        'first_centers': [list(x) for x in sites[:15]],
        'minimum_distance_sites': [list(x) for x in sites
                                   if (x[0]+DEN)**2+x[1]**2 == 181],
    }
    (out/'basilica_disk_summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    lines = [
        'VERIFIED using only exact rational and integer arithmetic.',
        f'{len(sites)} centers; {2*len(sites)} verified inverse-branch inclusions.',
        'All nearest-lattice decisions are strict.',
        f'Radius updates: {changed_passes} changing passes, then one unchanged pass.',
        f'Radius range: [{min(radii)}, {max(radii)}]; r0={radii[0]}.',
        'min |z_i+1| = sqrt(181)/64.',
        'beta belongs to the interior of D0.',
        'Every disk has distance > 1879/10000 from the critical value -1.',
        'Every inclusion has certified margin at least 1/65536.',
        'All local series parameters satisfy |u_i| < 127/1000.',
        f'Generation counts: {counts}',
    ]
    report = '\n'.join(lines)+'\n'
    (out/'verification_report.txt').write_text(report)
    print(report, end='')


if __name__ == '__main__':
    main()
