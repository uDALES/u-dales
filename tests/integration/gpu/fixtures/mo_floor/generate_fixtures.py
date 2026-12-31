#!/usr/bin/env python3
"""Regenerate the flat-floor base cases of the Monin-Obukhov and radiation parity cases.

Each subdirectory is a complete base case (expnr 310) for tests/integration/gpu/case_matrix.json:
the facet floor of tools/python/udprep/flat_floor.py on the 16 x 16 x 64 column of
tests/integration/thermo/thermo_case.py (dz = 20 m), its prof.inp and lscale.inp, and the
facet-type and scalar inputs the variant needs. The namelists live in
tests/integration/gpu/namelists/namoptions.310.*; the harness copies one over this directory.

    moist_flux   lGR floor, z0 = z0h = 2e-4 m, DYCOMS RF01 thl/qt (cloud above ~600 m):
                 prescribed-flux Monin-Obukhov facets (iwalltemp = 1), liquid-water longwave
                 radiation, the DYCOMS hook, the initm restart round trip
    tskin_dry    dry floor, z0 = 2e-4, z0h = 2e-5 m, Tfacinit 291 K, RF01 thl, qt = 0:
                 Monin-Obukhov facets from the facet temperature (iwalltemp = 2)
    tskin_moist  as tskin_dry with an lGR floor and the RF01 moisture: the resistance law
                 (iwalltemp = 2, iwallmoist = 2)
    smoke        dry floor, z0 = z0h = 0.1 m, thl 288/295 K step at 700 m, smoke scalar = 1
                 below 700 m: scalar-absorber longwave radiation

Run from the repository root with tools/python/.venv/bin/python; the files are committed, so
a rerun must reproduce them byte for byte (sorted, fixed formats).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
sys.path.insert(0, str(REPO_ROOT / "tests" / "integration" / "thermo"))
import thermo_case as tc  # noqa: E402

KTOT, DZ = 64, 20.0


def _clean(d: Path) -> None:
    d.mkdir(parents=True, exist_ok=True)
    for p in d.iterdir():
        if p.is_file() and p.name != "README.md":
            p.unlink()


def _finish(d: Path) -> None:
    # the harness copies the case namelist over the directory; the one thermo_case writes is not a fixture
    (d / f"namoptions.{tc.EXPNR}").unlink()


def main() -> None:
    zf = (np.arange(KTOT) + 0.5) * DZ

    d = HERE / "moist_flux"
    _clean(d)
    tc.write_case(d, u=7.0, v=-5.5, floor={"z0": 2.e-4, "z0h": 2.e-4}, ktot=KTOT, dz=DZ)
    _finish(d)

    d = HERE / "tskin_dry"
    _clean(d)
    thl, _ = tc.rf01_profiles(zf)
    tc.write_case(d, u=7.0, v=-5.5, floor={"z0": 2.e-4, "z0h": 2.e-5, "tfacinit": 291.0, "lgr": False},
                  thl=thl, qt=np.zeros(KTOT), ktot=KTOT, dz=DZ)
    _finish(d)

    d = HERE / "tskin_moist"
    _clean(d)
    tc.write_case(d, u=7.0, v=-5.5, floor={"z0": 2.e-4, "z0h": 2.e-5, "tfacinit": 291.0, "lgr": True},
                  ktot=KTOT, dz=DZ)
    _finish(d)

    d = HERE / "smoke"
    _clean(d)
    smoke = np.where(zf < 700.0, 1.0, 0.0)
    tc.write_case(d, u=7.0, v=-5.5, floor={"z0": 0.1, "z0h": 0.1, "lgr": False},
                  thl=np.where(zf < 700.0, 288.0, 295.0), qt=np.zeros(KTOT), sv=smoke[:, None],
                  ktot=KTOT, dz=DZ)
    _finish(d)


if __name__ == "__main__":
    main()
