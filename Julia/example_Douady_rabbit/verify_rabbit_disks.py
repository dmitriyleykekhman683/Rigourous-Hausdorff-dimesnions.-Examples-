"""Exact rational geometry verification for the algebraic Douady rabbit.

Python standard library only. The stored CSV is the untrusted candidate.
All certificate decisions use integers and fractions.Fraction. Decimal
floating-point values are used only in optional descriptive summaries.
"""
from collections import Counter

if not __debug__:
    raise RuntimeError('Run without -O or -OO: exact geometry checks require assertions')

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import csv
import json

BASE = Path(__file__).resolve().parent
PRECISION = 96
SCALE = 1 << PRECISION
DEN = 256
GRID = 1 << 18
H = F(1, DEN)
CX = F(-8831462807612647, 1 << 56)
CY = F(6709118349182419, 1 << 53)
CR = F(1, 1 << 55)


def sqrt_point(x):
    assert x >= 0
    n, d = x.numerator, x.denominator
    k = isqrt(n*SCALE*SCALE//d)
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


def root_of_rectangle(x, y):
    """Enclose the principal square root of a rectangle away from its cut."""
    xx, yy = square_interval(x), square_interval(y)
    distance = sqrt_interval((xx[0]+yy[0], xx[1]+yy[1]))
    re = sqrt_interval((max(F(0), (distance[0]+x[0])/2),
                        (distance[1]+x[1])/2))
    im = sqrt_interval((max(F(0), (distance[0]-x[1])/2),
                        (distance[1]-x[0])/2))
    if y[1] < 0:
        im = -im[1], -im[0]
    else:
        assert y[0] > 0, 'Rectangle crosses the real axis: split it first'
    return re, im, distance


def root_box(site, den=DEN):
    m, n = site
    x = F(m, den)-CX-CR, F(m, den)-CX+CR
    y = F(n, den)-CY-CR, F(n, den)-CY+CR
    return root_of_rectangle(x, y)


def nearest_coordinate(x, den=DEN):
    mid = (x[0]+x[1])/2
    y = den*mid+F(1, 2)
    k = y.numerator//y.denominator
    assert F(2*k-1, 2*den) < x[0] <= x[1] < F(2*k+1, 2*den)
    return k


def error_interval(re, im, target, den=DEN):
    dx = re[0]-F(target[0], den), re[1]-F(target[0], den)
    dy = im[0]-F(target[1], den), im[1]-F(target[1], den)
    xx, yy = square_interval(dx), square_interval(dy)
    return sqrt_interval((xx[0]+yy[0], xx[1]+yy[1]))


def check_parameter():
    x, y, r = CX, CY, CR
    re = x**3-3*x*y*y+2*(x*x-y*y)+x+1
    im = 3*x*x*y-y**3+4*x*y+y
    # Rouche: |P'(c0)| r > |P(c0)|+|3c0+2|r^2+r^3.
    assert abs(re)+abs(im) < r
    assert 6*x*y+4*y > 2
    assert abs(3*x+2)+3*abs(y) < 5
    assert 2*r > r+5*r*r+r**3
    assert CY-CR > 0
    # The unique root in this disk is in the upper half-plane. The
    # conjugate is another root, leaving only a real third root.
    return ((CX-CR, CX+CR), (CY-CR, CY+CR))


def main():
    if not __debug__:
        raise RuntimeError("Run without Python -O: proof checks use assertions")
    c_re, c_im = check_parameter()
    re, im, _ = root_of_rectangle((1-4*c_re[1], 1-4*c_re[0]),
                                  (-4*c_im[1], -4*c_im[0]))
    beta_re = (1+re[0])/2, (1+re[1])/2
    beta_im = im[0]/2, im[1]/2
    assert beta_re[0] > F(5, 4)
    seed = nearest_coordinate(beta_re), nearest_coordinate(beta_im)
    assert seed == (327, -123)
    # Preserve the coarse-lattice failure used by the manuscript's
    # general discussion: h=1/2 discovers a center at i, whose initial
    # radius-1/2 disk contains the critical value.
    assert (nearest_coordinate(beta_re, 2), nearest_coordinate(beta_im, 2)) == (3, -1)
    for site, target in [((3, -1), (3, -1)), ((-3, 1), (0, -2))]:
        a, b, _ = root_box(site, den=2)
        assert (nearest_coordinate(a, 2), nearest_coordinate(b, 2)) == target
    dx = square_interval(c_re)
    dy = square_interval((1-c_im[1], 1-c_im[0]))
    assert dx[1]+dy[1] < F(9, 100)  # |i-c| < 3/10 < 1/2.

    rows = list(csv.DictReader((BASE/'rabbit_disks.csv').open()))
    assert len(rows) == 17084
    sites = [(int(row['m']), int(row['n'])) for row in rows]
    assert len(set(sites)) == len(sites)
    radii = [F(int(row['radius_numerator_over_262144']), GRID) for row in rows]
    assert all(r >= H for r in radii)
    beta_error = error_interval(beta_re, beta_im, seed)[1]
    assert beta_error < radii[0]

    generated = [seed]
    index = {seed: 0}
    generations = [0]
    min_distance = F(100)
    min_clearance = F(100)
    min_margin = F(100)
    max_u = F(0)
    max_qnorm = F(0)
    for i, site in enumerate(generated):
        assert i < len(rows) and int(rows[i]['i']) == i and sites[i] == site
        a, b, d = root_box(site)
        target = nearest_coordinate(a), nearest_coordinate(b)
        pair = target, (-target[0], -target[1])
        targets = []
        for destination in pair:
            if destination not in index:
                index[destination] = len(generated)
                generated.append(destination)
                generations.append(generations[i]+1)
            targets.append(index[destination])
        assert targets == [int(rows[i]['j_plus']), int(rows[i]['j_minus'])]
        assert int(rows[i]['generation']) == generations[i]
        radius = radii[i]
        assert radius < d[0]
        ehi = error_interval(a, b, target)[1]
        sa = sqrt_point(d[0])[0]
        sb = sqrt_point(d[0]-radius)[0]
        delta_hi = radius/(sa+sb)
        min_distance = min(min_distance, d[0])
        min_clearance = min(min_clearance, d[0]-radius)
        max_u = max(max_u, radius/d[0])
        for j in targets:
            assert 0 <= j < len(rows)
            margin = radii[j]-ehi-delta_hi
            assert margin > F(23, 250000)
            min_margin = min(min_margin, margin)
            max_qnorm = max(max_qnorm, (ehi+delta_hi)/radii[j])
        if (i+1) % 4000 == 0:
            print(f'Checked {i+1} disks with exact fractions...', flush=True)
    assert generated == sites
    assert min(radii) == H
    assert max(radii) == F(3663, 131072)
    assert radii[0] == F(529, 131072)
    assert min_distance > F(5877, 50000)
    assert min_clearance > F(693, 6250)
    assert max_u < F(93, 1000)
    assert max_qnorm < F(24914, 25000)
    counts = [Counter(generations)[i] for i in range(max(generations)+1)]
    summary = {
        'map': 'z^2+c; c is the upper half-plane root of c^3+2c^2+c+1',
        'parameter_center_real_exact': str(CX),
        'parameter_center_imag_exact': str(CY),
        'parameter_disk_radius_exact': str(CR),
        'root_precision_bits': PRECISION,
        'disk_count': len(sites), 'branch_count': 2*len(sites),
        'lattice_denominator': DEN, 'radius_grid_denominator': GRID,
        'seed_site': seed, 'generation_counts': counts,
        'minimum_radius_exact': str(min(radii)),
        'maximum_radius_exact': str(max(radii)), 'r0_exact': str(radii[0]),
        'min_center_distance_verified_lower_bound': '0.11754',
        'critical_clearance_verified_lower_bound': '0.11088',
        'inclusion_margin_verified_lower_bound': '0.000092',
        'max_u_verified_upper_bound': '0.093',
        'max_qnorm_verified_upper_bound': '0.99656',
        'descriptive_beta_real': float(sum(beta_re)/2),
        'descriptive_beta_imag': float(sum(beta_im)/2),
        'descriptive_beta_error_upper': float(beta_error),
        'descriptive_min_distance_lower': float(min_distance),
        'descriptive_critical_clearance_lower': float(min_clearance),
        'descriptive_inclusion_margin_lower': float(min_margin),
        'descriptive_max_u_upper': float(max_u),
        'descriptive_max_qnorm_upper': float(max_qnorm),
    }
    (BASE/'rabbit_disk_summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    lines = [
        'VERIFIED using exact integers and rational intervals.',
        'The parameter disk contains exactly one root of P(c)=c^3+2c^2+c+1.',
        'This root has positive imaginary part and gives the superattracting period-3 rabbit.',
        'All 17084 nearest-lattice center decisions are strict and the exact search closes.',
        'All 34168 inverse-branch inclusions are verified for the exact parameter.',
        f'Radius range: [{min(radii)}, {max(radii)}]; r0={radii[0]}.',
        'beta belongs to the interior of D0 and |2 beta|>5/2.',
        'min |z_i-c| > 0.11754; min dist(c,D_i) > 0.11088.',
        'Every inverse-image inclusion has margin > 0.000092.',
        '|u_i| < 0.093 and (e_i+Delta_i)/r_destination < 0.99656.',
        'The h=1/2, initial-radius-1/2 construction fails because |i-c|<3/10.',
        f'Generation counts: {counts}',
    ]
    report = '\n'.join(lines)+'\n'
    (BASE/'verification_report.txt').write_text(report)
    print(report, end='')


if __name__ == '__main__':
    main()
