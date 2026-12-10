"""Recompute the 3D dimension enclosure from its two positive witnesses."""
from pathlib import Path
import hashlib
import json
import platform
import sys

import flint
import numba
import numpy as np
import scipy

from verify_dimension import verify_endpoint

HERE = Path(__file__).resolve().parent


def run():
    results = {}
    for kind, units in [('lower', 2577350), ('upper', 2578990)]:
        path = HERE / f'endpoint_{kind}_N96_t{units}.npz'
        with np.load(path, allow_pickle=False) as witness:
            assert int(witness['N']) == 96 and int(witness['R']) == 50
            assert int(witness['units']) == units and str(witness['kind']) == kind
            finite = bool(witness['finite']) if 'finite' in witness.files else False
            assert not finite
        result = verify_endpoint(path)
        assert result['passed'], f'The {kind} endpoint was not certified.'
        assert not result['finite_alphabet']
        result['sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
        results[kind] = result

    report = {
        'interval_certified': True,
        'interval': ['2.577350', '2.578990'],
        'N': 96,
        'R': 50,
        'certificates': results,
        'environment': {
            'python': sys.version,
            'platform': platform.platform(),
            'numpy': np.__version__,
            'scipy': scipy.__version__,
            'numba': numba.__version__,
            'python_flint': flint.__version__,
        },
        'assumptions': (
            'Section 7 interpolation, eigenfunction and lattice-tail estimates; '
            'IEEE-754 round-to-nearest basic arithmetic, with fastmath disabled. '
            'Arb at 128 bits encloses scalar constants and positive binomial '
            'power-series coefficients and remainders.'
        ),
    }
    (HERE / 'REPLAY_CERTIFICATE.json').write_text(
        json.dumps(report, indent=2) + '\n', encoding='utf-8'
    )
    print('CERTIFIED: 2.577350 < dimension < 2.578990.', flush=True)
    return report


if __name__ == '__main__':
    run()
