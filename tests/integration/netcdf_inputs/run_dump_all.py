#!/usr/bin/env python3
"""Input-dump test (runmode TEST_DUMP_INPUTS) on every runnable repository case.

The solver at UDALES_EXE reads the committed-style NetCDF inputs of each case (converted from the
REF text) and dumps its own arrays; every array is compared with the legacy parse of the REF text
(``test_input_dump.InputDumpTest.check_case``). The unit tests of ``test_input_dump.py`` cover a
chosen subset with their extra checks (distinct forcing, length-1 series, fixtures); this driver is
the campaign's "every case" sweep.

    UDALES_EXE=<solver> [UDALES_ENV_SCRIPT=<modules script>] python run_dump_all.py [rel ...]

Exit status 0: every case passed; 1: a case failed.
"""
import socket
import sys
import time
import traceback
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_bitwise  # noqa: E402
import test_input_dump as t  # noqa: E402
from bitwise import patch_namoptions  # noqa: E402


def _no_driver(case, expnr, ktot):
    # tests/cases/525: BCxm = 3 (driver inflow) without driver files; periodic x does not touch the vegetation
    patch_namoptions(case / f"namoptions.{expnr}", {"BC": {"BCxm": 1}, "DRIVER": {"idriver": 0}})


def _cold_start(case, expnr, ktot):
    # examples/102 is a warm start of a 2x2 run; the dump (1 rank) reads only the inputs
    patch_namoptions(case / f"namoptions.{expnr}", {"RUN": {"lwarmstart": False}})


# examples/950: BCxm = 3 needs the driver files of 949 for the 1-rank layout (the committed ones are for 2x2)
PREPARE = {"tests/cases/525": _no_driver, "examples/950": _no_driver, "examples/102": _cold_start}


def main(argv):
    cases = argv[1:] or run_bitwise.runnable_cases()
    print(f"host {socket.gethostname()}  UDALES_EXE={t.os.environ.get('UDALES_EXE')}")
    rc = 0
    check = t.InputDumpTest("check_case")
    for rel in cases:
        t0 = time.time()
        try:
            check.check_case(rel, rel.rsplit("/", 1)[1], prepare=PREPARE.get(rel))
            status = "PASS"
        except unittest.SkipTest as e:
            status = f"SKIP ({e})"
        except Exception:  # noqa: BLE001
            status = "FAIL\n" + traceback.format_exc()
            rc = 1
        print(f"dump {rel}: {status} ({time.time() - t0:.1f} s)", flush=True)
    return rc


if __name__ == "__main__":
    sys.exit(main(sys.argv))
