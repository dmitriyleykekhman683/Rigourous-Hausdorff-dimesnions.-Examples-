"""Reproduce the exact decimal bracket with an independent C++ verifier."""
if not __debug__:
    raise RuntimeError('Run without -O or -OO: exact geometry checks require assertions')

from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
import argparse
import csv
import os
import re
import shlex
import struct
import subprocess
import sys

BASE = Path(__file__).resolve().parent
TRIALS = (('lower', '1.268354815'), ('upper', '1.268354816'))


def compile_verifier(destination):
    compiler = shlex.split(os.environ.get('CXX', 'g++'))
    command = compiler + ['-std=c++17', '-O3', '-fno-fast-math',
                         '-ffp-contract=off', str(BASE/'verify.cc'),
                         '-o', str(destination)]
    if 'MPFR_LIBS' in os.environ:
        options = [shlex.split(os.environ['MPFR_LIBS'])]
    elif sys.platform.startswith('linux'):
        options = [['-l:libmpfr.so.6'], ['-lmpfr']]
    else:
        options = [['-lmpfr']]
    for flags in options:
        result = subprocess.run(command+flags, capture_output=True, text=True)
        if result.returncode == 0:
            return
    raise RuntimeError(result.stderr)


def check_geometry_matches_csv(path):
    data = path.read_bytes()
    n, degree, s = struct.unpack_from('<iid', data)
    if (n, degree) != (1510, 12):
        raise RuntimeError('Unexpected certificate size or degree')
    rows = list(csv.DictReader((BASE/'basilica_disks.csv').open()))
    if len(rows) != n:
        raise RuntimeError('Unexpected CSV length')
    radii_offset = 16+16*n
    edges_offset = radii_offset+8*n
    for i, row in enumerate(rows):
        center = struct.unpack_from('<dd', data, 16+16*i)
        radius, = struct.unpack_from('<d', data, radii_offset+8*i)
        targets = struct.unpack_from('<ii', data, edges_offset+8*i)
        expected_center = int(row['m'])/64, int(row['n'])/64
        expected_radius = int(row['radius_numerator_over_65536'])/65536
        expected_targets = int(row['j_plus']), int(row['j_minus'])
        if (center, radius, targets) != (expected_center, expected_radius, expected_targets):
            raise RuntimeError('Binary certificate differs from the exact disk construction')


def check_report(line, label, trial):
    pattern = (r's (\S+) centers (\d+) residual \[([^,]+), ([^\]]+)\] '
               r'H \[([^,]+), ([^\]]+)\] max Q (\S+) max tail (\S+) '
               r'max u (\S+) K (\d+) L (\d+) s_interval \[([^,]+), ([^\]]+)\]')
    match = re.fullmatch(pattern, line.strip())
    if not match:
        raise RuntimeError('Unrecognized verifier report')
    s, n, lo, hi, hlo, hhi, qnorm, tail, u, degree, order, slo, shi = match.groups()
    if float(s) != float(trial) or (int(n), int(degree), int(order)) != (1510, 12, 36):
        raise RuntimeError('Unexpected exponent, disk count, or polynomial order')
    # 17-digit printing round-trips the actual binary64 bounds. Fraction
    # compares these endpoints with the requested EXACT decimal exponent.
    exact = lambda x: F(float(x))
    if not exact(slo) <= F(trial) <= exact(shi):
        raise RuntimeError('Exact decimal exponent was not enclosed')
    if not (exact(hlo) >= F('0.988') and exact(hhi) <= F('14.418')):
        raise RuntimeError('The displayed positivity bounds did not pass')
    if not (exact(qnorm) < F('0.999673') and exact(tail) < F('1.7e-32')
            and exact(u) < F('0.127')):
        raise RuntimeError('The displayed series bounds did not pass')
    if label == 'lower':
        good = exact(lo) >= F('2.8e-10') and exact(hi) <= F('4.1e-9')
    else:
        good = exact(lo) >= F('-2e-9') and exact(hi) <= F('-1.35e-10')
    if not good:
        raise RuntimeError('The displayed residual bounds did not pass')


def negative_checks(binary, certificate, directory):
    source = certificate.read_bytes()
    n, degree = struct.unpack_from('<ii', source)
    radii_offset = 16+16*n
    edges_offset = radii_offset+8*n
    coefficients_offset = edges_offset+8*n
    cases = []
    changed = bytearray(source)
    struct.pack_into('<d', changed, radii_offset, 0.)
    cases.append(('zero_radius', changed, 'invalid radius'))
    changed = bytearray(source)
    struct.pack_into('<i', changed, edges_offset, n)
    cases.append(('invalid_destination', changed, 'invalid edge'))
    changed = bytearray(source)
    struct.pack_into('<d', changed, coefficients_offset+8, 0.125)
    cases.append(('nonhermitian', changed, 'non-Hermitian'))
    changed = bytearray(source)
    struct.pack_into('<d', changed, coefficients_offset, -1.)
    cases.append(('nonpositive', changed, 'positivity'))
    cases.append(('truncated', source[:-32], 'incomplete certificate'))
    cases.append(('trailing_data', source+b'bad', 'trailing certificate data'))
    # A positive constant test family is insufficient: its residual changes
    # sign over these disks. This exercises the final residual-sign test.
    changed = bytearray(source[:coefficients_offset])
    block = bytearray(16*(degree+1)**2)
    struct.pack_into('<d', block, 0, 1.)
    changed.extend(block*n)
    cases.append(('constant_family', changed, 'inconclusive sign'))
    for name, payload, reason in cases:
        path = directory/(name+'.bin')
        path.write_bytes(payload)
        run = subprocess.run([str(binary), str(path)], capture_output=True, text=True)
        if run.returncode == 0 or reason not in run.stderr:
            raise RuntimeError('Invalid certificate was not rejected as expected: '+name)
    print('Negative checks passed: zero radius, invalid destination, non-Hermitian '
          'coefficients, nonpositive family, truncated file, trailing data, '
          'and an inconclusive constant family.', flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--verify-stored', action='store_true',
                        help='verify supplied coefficient certificates without NumPy')
    args = parser.parse_args()
    if sys.byteorder != 'little':
        raise RuntimeError('Binary certificates require a little-endian host')
    # Reconstruct and verify the geometry from exact parameter c=-1.
    subprocess.run([sys.executable, str(BASE/'verify_basilica_disks.py')], check=True)
    with TemporaryDirectory(prefix='basilica-dimension-') as folder:
        temp = Path(folder)
        binary = temp/'verify'
        compile_verifier(binary)
        for label, trial in TRIALS:
            if args.verify_stored:
                path = BASE/(label+'.bin')
            else:
                path = temp/(label+'.bin')
                subprocess.run([sys.executable, str(BASE/'generate.py'), '--s', trial,
                                '--degree', '12', '--output', str(path)], check=True)
            check_geometry_matches_csv(path)
            result = subprocess.run([str(binary), str(path)], capture_output=True,
                                    text=True, check=True)
            print(result.stdout, end='', flush=True)
            check_report(result.stdout, label, trial)
            if label == 'lower':
                lower_certificate = path
        negative_checks(binary, lower_certificate, temp)
    print('CERTIFIED: 1.268354815 < dim_H J(z^2-1) < 1.268354816', flush=True)


if __name__ == '__main__':
    main()
