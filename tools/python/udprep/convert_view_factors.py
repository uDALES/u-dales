"""Convert dense view factors (vf.nc.inp.<expnr>) to sparse (vfsparse.inp.<expnr>).

The solver and the preprocessing only support sparse view factors (#457). Use
this for a case that still has a dense file and should not be preprocessed again::

    cd <u-dales>/tools/python
    python -m udprep.convert_view_factors <case>/vf.nc.inp.<expnr>

It writes ``vfsparse.inp.<expnr>`` next to the input with ``write_vfsparse`` (same
threshold and format as the preprocessing) and prints the ``nnz`` to set in
``&ENERGYBALANCE``, together with ``lvfsparse = .true.``. The dense file is kept.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy import sparse

from udgeom.view3d import VFSPARSE_THRESHOLD, count_sparse_entries, write_vfsparse

DENSE_PREFIX = "vf.nc.inp."


def convert_view_factors(
    dense_path: str | Path,
    sparse_path: str | Path | None = None,
    *,
    overwrite: bool = False,
) -> tuple[Path, int]:
    """Write the sparse equivalent of a dense view-factor file.

    Parameters
    ----------
    dense_path : path
        ``vf.nc.inp.<expnr>``.
    sparse_path : path, optional
        Output file; default ``vfsparse.inp.<expnr>`` next to the input.
    overwrite : bool
        Replace an existing output file.

    Returns
    -------
    (path, int)
        The file written and its number of entries (``nnz``).
    """
    import netCDF4

    dense_path = Path(dense_path)
    if sparse_path is None:
        if not dense_path.name.startswith(DENSE_PREFIX):
            raise ValueError(
                f"{dense_path.name} is not named {DENSE_PREFIX}<expnr>; give the output file"
            )
        expnr = dense_path.name[len(DENSE_PREFIX):]
        sparse_path = dense_path.with_name(f"vfsparse.inp.{expnr}")
    sparse_path = Path(sparse_path)
    if sparse_path.exists() and not overwrite:
        raise FileExistsError(f"{sparse_path} exists; not overwritten")

    with netCDF4.Dataset(dense_path) as ds:
        ds.set_auto_mask(False)
        # stored in Fortran/MATLAB order: vf(n, m), from n to m, reads transposed
        vf = np.asarray(ds.variables["view factor"][:]).T
    if vf.ndim != 2 or vf.shape[0] != vf.shape[1]:
        raise ValueError(f"'view factor' in {dense_path} is not square: {vf.shape}")
    if not np.isfinite(vf).all():
        raise ValueError(f"'view factor' in {dense_path} has non-finite values")

    # select the entries first: a float64 copy of the dense matrix would add twice
    # the memory of the float32 one, in the files this is meant for
    rows, cols = np.nonzero(vf >= VFSPARSE_THRESHOLD)
    entries = sparse.coo_matrix(
        (vf[rows, cols].astype(float), (rows, cols)), shape=vf.shape
    )
    write_vfsparse(sparse_path, entries)
    return sparse_path, count_sparse_entries(sparse_path)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Convert vf.nc.inp.<expnr> (dense) to vfsparse.inp.<expnr> (sparse)."
    )
    parser.add_argument("dense", type=Path, help="dense view-factor file, vf.nc.inp.<expnr>")
    parser.add_argument("-o", "--output", type=Path, help="output file (default: vfsparse.inp.<expnr> next to the input)")
    parser.add_argument("--overwrite", action="store_true", help="replace an existing output file")
    args = parser.parse_args(argv)
    path, nnz = convert_view_factors(args.dense, args.output, overwrite=args.overwrite)
    print(f"Wrote {path}")
    print("Set in &ENERGYBALANCE:")
    print("lvfsparse = .true.")
    print(f"nnz = {nnz}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
