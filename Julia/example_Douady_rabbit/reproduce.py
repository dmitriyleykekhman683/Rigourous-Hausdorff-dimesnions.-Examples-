"""Reproduce the exact decimal bracket with an independent C++ verifier."""
if not __debug__:
    raise RuntimeError('Run without -O or -OO: exact geometry checks require assertions')

from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
import argparse
import csv
import gzip
import hashlib
import os
import re
import shlex
import struct
import subprocess
import sys

BASE = Path(__file__).resolve().parent
TRIALS = (('lower', '1.39345485630'), ('upper', '1.39345485634'))
STORED_SHA256 = {
    'lower': '79b230dd96da8b3d3d1dd64a3dbc85b35555ad9259b2c85e2dd9cd6d1d8d1e38',
    'upper': 'ff919524e1c131857d747b5996a7099ada257c979f6a80bee6bcb6dd2808b4a9',
}


def unpack_certificate(label, destination):
    """Restore the exact stored bytes, checking length and SHA-256."""
    path = destination/(label+'.bin')
    expected_size = 33621328
    digest = hashlib.sha256()
    size = 0
    with gzip.open(BASE/(label+'.bin.gz'), 'rb') as source, path.open('wb') as output:
        while True:
            block = source.read(1024*1024)
            if not block:
                break
            size += len(block)
            if size > expected_size:
                raise RuntimeError('Stored certificate is longer than expected: '+label)
            digest.update(block)
            output.write(block)
    if size != expected_size or digest.hexdigest() != STORED_SHA256[label]:
        raise RuntimeError('Stored certificate length or checksum mismatch: '+label)
    return path


def check_parameter_binding():
    from verify_rabbit_disks import CX, CY, CR, check_parameter
    check_parameter()
    header=(BASE/'ball.hpp').read_text()
    body=header.split('inline B rabbit_c(){',1)[1].split('\n}',1)[0]
    match=re.search(r'return B\(C\(([^,]+),([^)]+)\),([^)]+)\);',body)
    if not match or tuple(F(float.fromhex(x.strip())) for x in match.groups())!=(CX,CY,CR):
        raise RuntimeError('C++ parameter ball differs from the exact root-isolation proof')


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
    if (n, degree) != (17084, 10):
        raise RuntimeError('Unexpected certificate size or degree')
    rows = list(csv.DictReader((BASE/'rabbit_disks.csv').open()))
    if len(rows) != n:
        raise RuntimeError('Unexpected CSV length')
    radii_offset = 16+16*n
    edges_offset = radii_offset+8*n
    for i, row in enumerate(rows):
        center = struct.unpack_from('<dd', data, 16+16*i)
        radius, = struct.unpack_from('<d', data, radii_offset+8*i)
        targets = struct.unpack_from('<ii', data, edges_offset+8*i)
        expected_center = int(row['m'])/256, int(row['n'])/256
        expected_radius = int(row['radius_numerator_over_262144'])/262144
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
    if float(s) != float(trial) or (int(n), int(degree), int(order)) != (17084, 10, 24):
        raise RuntimeError('Unexpected exponent, disk count, or polynomial order')
    # 17-digit printing round-trips the actual binary64 bounds. Fraction
    # compares these endpoints with the requested EXACT decimal exponent.
    exact = lambda x: F(float(x))
    if not exact(slo) <= F(trial) <= exact(shi):
        raise RuntimeError('Exact decimal exponent was not enclosed')
    if not (exact(hlo) >= F('0.9255') and exact(hhi) <= F('32.210')):
        raise RuntimeError('The displayed positivity bounds did not pass')
    if not (exact(qnorm) < F('0.99656') and exact(tail) < F('2.7e-24')
            and exact(u) < F('0.093')):
        raise RuntimeError('The displayed series bounds did not pass')
    if label == 'lower':
        good = exact(lo) >= F('5e-12') and exact(hi) <= F('2.1e-10')
    else:
        good = exact(lo) >= F('-2e-10') and exact(hi) <= F('-5e-12')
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
    if not __debug__:
        raise RuntimeError('Run without Python -O: exact geometry checks use assertions')
    if sys.byteorder != 'little':
        raise RuntimeError('Binary certificates require a little-endian host')
    # Prove the algebraic parameter enclosure and verify the disk geometry.
    check_parameter_binding()
    subprocess.run([sys.executable, str(BASE/'verify_rabbit_disks.py')], check=True)
    with TemporaryDirectory(prefix='rabbit-dimension-') as folder:
        temp = Path(folder)
        binary = temp/'verify'
        compile_verifier(binary)
        if not args.verify_stored:
            subprocess.run([sys.executable, str(BASE/'generate.py'), '--output-dir',
                            str(temp), '--degree', '10'], check=True)
        for label, trial in TRIALS:
            if args.verify_stored:
                path = unpack_certificate(label, temp)
            else:
                path = temp/(label+'.bin')
            check_geometry_matches_csv(path)
            result = subprocess.run([str(binary), str(path)], capture_output=True,
                                    text=True, check=True)
            print(result.stdout, end='', flush=True)
            check_report(result.stdout, label, trial)
            if label == 'lower':
                lower_certificate = path
        negative_checks(binary, lower_certificate, temp)
    print('CERTIFIED: 1.39345485630 < dim_H J(z^2+c_rabbit) < 1.39345485634', flush=True)


if __name__ == '__main__':
    main()
