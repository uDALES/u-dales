"""Helpers for integration tests that stage a committed case and change its inputs (#437).

The committed cases carry their solver inputs as NetCDF (``udales.nc.inp.NNN`` ...). A test
that edits namoptions (nsv, libm, grid) or the initial profiles/forcing of a staged copy
rebuilds those files with :func:`restage_inputs`, which keeps their data, applies the edits
and re-stamps the signature from the edited namoptions. The solver's signature check stays
strict; nothing here relaxes it.

Because the signature is re-stamped, :func:`restage_inputs` itself must not let a stale file
through: it REFUSES (``ValueError``) a change of ``itot``, ``jtot``, ``ktot``, ``xlen`` or ``ylen``
(against the grid the existing files were built for) when the case has ``/ibm`` point lists,
whose 1-based indices belong to that grid. It validates only that; the writer checks array
shapes against the new namoptions (``ktot``, ``nsv``), nothing checks that the geometry or the
profiles still make physical sense. Rebuild such a case with the preprocessing instead.
"""
from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "tools" / "python"))

from udbase import write_input_groups  # noqa: E402
from udbase_inputs.legacy import load_case_config  # noqa: E402
from udbase_inputs.ncio import read_input_file  # noqa: E402
from udbase_inputs.schema import file_name  # noqa: E402

#: component files first: a forcing file records the id of the component it drives
KINDS = ("udales", "udales_forcing", "veg", "veg_forcing")


def restage_inputs(case_dir, expnr, edits=None):
    """Rewrite the NetCDF input files of a staged case against its current namoptions.

    ``edits`` is ``{kind: {group: {variable: array}}}``: variables replaced (or added) in the
    existing groups, e.g. ``{"udales": {"/init": {"u": zeros}}}``. Every other variable is
    carried over unchanged. A kind that does not exist yet is created from its edits alone.
    Returns ``{kind: path}``. Raises ``ValueError`` (from the writer) when the data does not fit
    the new namoptions, e.g. a changed ``ktot``.
    """
    case_dir, expnr, edits = Path(case_dir), str(expnr), edits or {}
    data = {}
    old = case_dir / file_name("udales", expnr)
    if old.is_file():
        _, odata, oattrs = read_input_file(old)
        if any(g.startswith("/ibm") for g in odata):
            cfg = load_case_config(case_dir, expnr)
            now = {"itot": cfg.itot, "jtot": cfg.jtot, "ktot": cfg.ktot, "xlen": cfg.xlen, "ylen": cfg.ylen}
            changed = {k: (float(oattrs[f"sig_{k}"]), float(v)) for k, v in now.items()
                       if float(oattrs[f"sig_{k}"]) != float(v)}
            if changed:
                raise ValueError(
                    f"{old}: the case has /ibm point lists (1-based indices on the grid they were built "
                    f"for) and namoptions changes the grid/domain {changed} (file, namoptions): restaging "
                    "would stamp stale indices as valid; regenerate the IBM inputs instead")
    for kind in KINDS:
        path = case_dir / file_name(kind, expnr)
        if path.is_file():
            data[kind] = {g: dict(v) for g, v in read_input_file(path)[1].items() if v}
            path.unlink()
    for kind, groups in edits.items():
        for group, variables in groups.items():
            data.setdefault(kind, {}).setdefault(group, {}).update(variables)
    out = {}
    for kind in KINDS:
        if kind in data:
            out[kind] = write_input_groups(case_dir, kind, data[kind], expnr=expnr)
    return out
