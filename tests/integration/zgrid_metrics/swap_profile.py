#!/usr/bin/env python3
"""Replace the /init profile group of a staged case's udales.nc.inp.NNN by a legacy prof.inp text.

Usage: swap_profile.py CASE_DIR PROF_TEXT

The committed tests/cases/100 carries its profile in NetCDF; the stretched modes of
run_test.sh need a different vertical grid, kept as the small text file
prof_stretched.inp.100 and merged in here (read with the solver's own text parser).
"""
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "python"))
import udbase  # noqa: E402
from udbase_inputs import legacy  # noqa: E402
from udbase_inputs.convert import G_INIT  # noqa: E402


def main(case_dir, prof_text):
    cfg = legacy.load_case_config(case_dir)
    prof = legacy.read_prof(prof_text, cfg.ktot)
    print(udbase.write_input_groups(case_dir, "udales", {G_INIT: prof}, expnr=cfg.expnr, cfg=cfg))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
