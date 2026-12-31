"""Generate candidate disks for the Douady rabbit; verify separately.

This reproduces the geometry used in the earlier rabbit computation.
Requires NumPy. Run verify_rabbit_disks.py afterwards.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from pathlib import Path
import csv
import json
import numpy as np

BASE = Path(__file__).resolve().parent
DEN = 256
GRID = DEN*1024
C0 = complex(float.fromhex('-0x1.f602b2b7eace7p-4'),
             float.fromhex('0x1.7d5e857f585d3p-1'))


def main():
    beta = (1+np.sqrt(1-4*C0))/2

    def nearest(z):
        return round(z.real*DEN), round(z.imag*DEN)

    sites = [nearest(beta)]
    index = {sites[0]: 0}
    generations = [0]
    targets = []
    for i, (m, n) in enumerate(sites):
        root = np.sqrt(complex(m/DEN, n/DEN)-C0)
        pair = []
        for w in (root, -root):
            site = nearest(w)
            if site not in index:
                index[site] = len(sites)
                sites.append(site)
                generations.append(generations[i]+1)
            pair.append(index[site])
        targets.append(pair)
    assert len(sites) == 17084
    z = np.array([complex(m/DEN, n/DEN) for m, n in sites])
    targets = np.array(targets, dtype=np.int32)
    d = abs(z-C0)
    g = np.sqrt(z-C0)
    e = abs(g[:, None]*np.array([[1, -1]])-z[targets])
    radii = np.full(len(z), 1/DEN)
    for iteration in range(200):
        if np.any(d <= radii):
            raise RuntimeError('A candidate disk meets the critical value')
        displacement = radii/(np.sqrt(d)+np.sqrt(d-radii))
        new = radii.copy()
        np.maximum.at(new, targets, e+displacement[:, None]+1/(40*DEN))
        largest_increment = float(max(new-radii))
        if largest_increment < 1e-14:
            break
        radii = new
    # This final enlargement can change source-image bounds, so the
    # separate verifier rechecks every inclusion on the rounded disks.
    units = np.ceil(radii*GRID).astype(np.int64)
    with (BASE/'rabbit_disks.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['i', 'm', 'n', 'radius_numerator_over_262144',
                         'j_plus', 'j_minus', 'generation'])
        for i, (m, n) in enumerate(sites):
            writer.writerow([i, m, n, int(units[i]),
                             int(targets[i, 0]), int(targets[i, 1]), generations[i]])
    summary = {
        'candidate_only': True, 'disk_count': len(sites),
        'lattice_denominator': DEN, 'radius_grid_denominator': GRID,
        'radius_passes_attempted': iteration+1,
        'stopped_by_tolerance': largest_increment < 1e-14,
        'stopping_largest_increment': largest_increment,
        'radius_iteration_tolerance': '1e-14',
        'radius_update_margin_exact': '1/10240',
        'minimum_radius_units': int(min(units)),
        'maximum_radius_units': int(max(units)),
        'r0_units': int(units[0]),
        'generation_counts': np.bincount(generations).tolist(),
    }
    (BASE/'candidate_generation_summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps(summary, indent=2))
    print('Candidate geometry written; exact verification is still required.')


if __name__ == '__main__':
    main()
