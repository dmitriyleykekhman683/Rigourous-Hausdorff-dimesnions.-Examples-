"""Verify the full 4D dimension enclosure from two frozen positive witnesses.

Run beside verify_dimension.py and the two endpoint .npz files.
REPLAY_CERTIFICATE.json is written only after both full checks pass.
"""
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
    specs = [
        ("lower", "endpoint_lower_t3180000.npz", 3180000),
        ("upper", "endpoint_upper_t3250000.npz", 3250000),
    ]
    results = {}
    for kind, name, units in specs:
        path = HERE / name
        with np.load(path, allow_pickle=False) as witness:
            assert int(witness["N"]) == 28
            assert int(witness["R"]) == 16
            assert int(witness["units"]) == units
            assert str(witness["kind"]) == kind
            # Both endpoints concern the full infinite alphabet.
            finite = bool(witness["finite"]) if "finite" in witness.files else False
            assert not finite

        result = verify_endpoint(path)
        assert result["passed"], f"The {kind} endpoint was not certified."
        assert not result["finite_alphabet"]
        result["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        results[kind] = result

    report = {
        "dimension_interval": ["3.180", "3.250"],
        "interval_certified": True,
        "N": 28,
        "R": 16,
        "certificates": results,
        "environment": {
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "numba": numba.__version__,
            "python_flint": flint.__version__,
        },
        "assumptions": (
            "The manuscript Section 7 interpolation, eigenfunction and "
            "lattice-tail estimates; standard IEEE-754 round-to-nearest "
            "basic arithmetic. Scalar transcendental bounds are computed "
            "with Arb. No MATLAB/INTLAB execution is claimed."
        ),
    }
    (HERE / "REPLAY_CERTIFICATE.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print("CERTIFIED: 3.180 < dim_H J_E < 3.250.", flush=True)
    return report


if __name__ == "__main__":
    run()
