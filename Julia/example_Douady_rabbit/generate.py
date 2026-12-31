"""Numerical rabbit polynomial candidates; acceptance requires verify.cc."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from pathlib import Path
import argparse
import csv
import json
import numpy as np

BASE = Path(__file__).resolve().parent
C0 = complex(float.fromhex('-0x1.f602b2b7eace7p-4'),
             float.fromhex('0x1.7d5e857f585d3p-1'))
TRIALS = (('lower', '1.39345485630'), ('upper', '1.39345485634'))


def disks():
    rows = list(csv.DictReader((BASE/'rabbit_disks.csv').open()))
    assert len(rows) == 17084
    assert all(int(row['i']) == i for i, row in enumerate(rows))
    z = np.array([complex(int(row['m'])/256, int(row['n'])/256) for row in rows])
    j = np.array([[int(row['j_plus']), int(row['j_minus'])] for row in rows], dtype=np.int32)
    r = np.array([int(row['radius_numerator_over_262144'])/262144 for row in rows])
    return z, j, r


def matrices(z, targets, r, s, degree):
    g = np.sqrt(z-C0)
    u = r/(z-C0)
    b = (2*abs(g))**(-s/2)
    result = []
    for branch, j in zip((g, -g), targets.T):
        q = np.zeros((len(z), degree+1), dtype=complex)
        weight = q.copy()
        q[:, 0] = (branch-z[j])/r[j]
        weight[:, 0] = b
        term = branch/r[j]
        for n in range(1, degree+1):
            term = term*u*(0.5-(n-1))/n
            q[:, n] = term
            weight[:, n] = weight[:, n-1]*u*(-s/4-(n-1))/n
        a = np.empty((len(z), degree+1, degree+1), dtype=complex)
        a[:, :, 0] = weight
        for k in range(1, degree+1):
            for n in range(degree+1):
                a[:, n, k] = np.sum(a[:, :n+1, k-1]*q[:, n::-1], axis=1)
        result.append(a)
    return result


def candidate(s, degree=10, tol=2e-13, maxiter=500):
    z, j, r = disks()
    aa = matrices(z, j, r, s, degree)
    adj = [a.conj().transpose(0, 2, 1).copy() for a in aa]
    h = np.zeros((len(z), degree+1, degree+1), dtype=complex)
    h[:, 0, 0] = 1
    history = []
    for it in range(maxiter):
        new = sum((a @ h[dest]) @ astar for a, dest, astar in zip(aa, j.T, adj))
        eta = float(new[0, 0, 0].real)
        if not (np.isfinite(eta) and eta > 0):
            raise RuntimeError('Invalid normalization')
        new /= eta
        change = float(np.max(abs(new-h)))
        history.append((it, change, eta))
        h = new
        if (it+1) % 25 == 0:
            print(f'  update {it+1}: coefficient change {change:.6g}', flush=True)
        if change < tol:
            break
    h = (h+h.conj().transpose(0, 2, 1))/2
    for k in range(degree+1):
        h[:, k, k] = h[:, k, k].real
        for l in range(k):
            h[:, l, k] = h[:, k, l].conj()
    return h, history


def write(path, s, degree, h):
    z, j, r = disks()
    with Path(path).open('wb') as f:
        for block in (np.array([len(z), degree], np.int32), np.array([s], np.float64),
                      z, r, j, h):
            block.tofile(f)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output-dir', type=Path, default=BASE)
    parser.add_argument('--degree', type=int, default=10)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = {}
    for label, trial in TRIALS:
        print(f'Constructing {label} candidate at exact decimal trial {trial}...', flush=True)
        h, history = candidate(float(trial), args.degree)
        write(args.output_dir/(label+'.bin'), float(trial), args.degree, h)
        with (args.output_dir/('convergence_'+label+'.csv')).open('w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['iteration_r', 'coefficient_change', 'normalization_eta'])
            writer.writerows(history)
        summary[label] = {
            'exact_decimal_trial': trial, 'initial_family': 'constant one',
            'degree': args.degree, 'iterations': len(history),
            'last_change': history[-1][1], 'last_normalization': history[-1][2],
            'stopped_by_tolerance': history[-1][1] < 2e-13,
            'normalization': 'H_0(z_0)=1', 'coefficients_exactly_hermitian': True}
        print(json.dumps(summary[label]), flush=True)
    (args.output_dir/'generation_summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print('Both candidate files written. Independent verification is required.', flush=True)


if __name__ == '__main__':
    main()
