"""Scalar field preprocessing for uDALES.

Generates the scalar initial profiles (``/init/sv`` of udales.nc.inp, formerly scalar.inp) and optional point/line scalar
source files (scalarsources.inp) for passive or reactive tracer
simulations.
"""
from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

from udbase_inputs.schema import file_name, group_path, var_name

from . import _netcdf_io as _nc
from ._section import Section, SectionSpec

DEFAULTS: Dict[str, Any] = Section.load_defaults_json().get("scalars", {})
FIELDS: List[str] = list(DEFAULTS.keys())

class ScalarsSection(Section):
    def run_all(self) -> None:
        """Run scalar preprocessing steps."""
        steps = [
            ("generate_scalar", self.generate_scalar),
            ("write_scalar", self.write_scalar),
        ]
        if self.lscasrc or self.lscasrcl:
            steps.extend(
                [
                    ("generate_scalarsources", self.generate_scalarsources),
                    ("write_scalarsources", self.write_scalarsources),
                ]
            )
        self.run_steps("scalars", steps)

    def generate_scalar(self) -> None:
        """Generate scalar initial conditions"""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        if self.nsv > 0:
            if self.nsv > 5:
                raise ValueError("nsv (number of scalar variables) cannot exceed 5 in current implementation")
            
            sc = np.zeros((self.ktot, self.nsv + 1), dtype=float)
            sc[:, 0] = self.zt
            for idx, name in enumerate(("sv10", "sv20", "sv30", "sv40", "sv50"), start=1):
                if idx <= self.nsv:
                    sc[:, idx] = float(getattr(self, name))
            self.sim.sc = sc

    def write_scalar(self, force: bool = False) -> None:
        """Write the scalar profiles to ``/init/sv`` of udales.nc.inp.

        An existing ``sv`` (custom ones from ``prep.forcing.set_profiles`` or a converted
        scalar.inp) is kept with a warning unless ``force``; ``/init`` must also sit on the
        case's vertical grid (a single stage refuses when it does not).

        ``sv(nsv, zt)``, at full precision.  The other variables
        of ``/init`` (the profiles written by the forcing stage) are kept, so that stage must
        have run: the file and its ``/init`` group must exist.
        """
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")

        if self.nsv > 0:
            if not hasattr(self.sim, "sc"):
                self.generate_scalar()

            g_init = group_path("udales", "init")
            v_sv = var_name("udales", "init", "sv")
            ufname = file_name("udales", self.expnr)
            existing, why = _nc.existing(self.sim, "udales")
            init = None if existing is None else existing.get(g_init)
            if init is None:
                if existing is not None:
                    why = f"{ufname} has no {g_init} group"
                raise ValueError(
                    f"cannot write the scalar profiles into {g_init} of {ufname} "
                    f"in {self.path}: {why}; write the initial profiles first (forcing stage "
                    "write_prof), or delete a stale file / rerun the preprocessing")
            with _nc.forcing_rollback(self.sim):     # a failing write leaves /nudge in place
                if v_sv in init and not force:
                    if _nc.keep_init(self.sim, init, "write_scalar") is not None:
                        warnings.warn(f"{g_init}/{v_sv} of {ufname} in {self.path} "
                                      "already exists; NOT overwriting (write_scalar(force=True) "
                                      "replaces it).", stacklevel=1)
                        return
                sc = np.asarray(self.sc, dtype=float)
                sv = sc[:, 1:].T
                _nc.write(self.sim, "udales", {g_init: {**init, v_sv: np.ascontiguousarray(sv)}})

    def generate_scalarsources(self) -> None:
        """Generate scalar sources"""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        
        if self.lscasrcr:
            raise ValueError("Network of point sources not currently implemented... "
                             "only support lscasrc (for point sources) or lscasrcl (for line sources)")

        if (self.lscasrc or self.lscasrcl) and self.nsv < 1:
            raise ValueError( "Must set non-zero positive nsv under &SCALARS, since lscasrc or lscasrcl or both are enabled." )

        if self.lscasrc:
            if (self.nscasrc < 1):
                raise ValueError( "Must set non-zero positive nscasrc under &SCALARS, since lscasrc is set to true." )
            if (self.nscasrc < 2) and (
                self.xS == -1.0
                or self.yS == -1.0
                or self.zS == -1.0
                or self.SSp == -1.0
                or self.sigSp == -1.0 ):
                raise ValueError("Must set appropriate xS, yS, zS, SSp and sigSp under &INPS for a scalar point source.")
            src = np.zeros((self.nscasrc, 5), dtype=float)
            if self.nscasrc == 1:
                src[0, :] = [
                    float(self.xS),
                    float(self.yS),
                    float(self.zS),
                    float(self.SSp),
                    float(self.sigSp),
                ]
            self.sim.scasrcp = src
            if self.nscasrc > 1 or self.nsv > 1:
                warnings.warn( "Manually set appropriate xS, yS, zS, SSp and sigSp "
                               "for scalar source points in scalarsourcep.inp. files",
                               stacklevel=2 )

        if self.lscasrcl:
            if (self.nscasrcl < 1):
                raise ValueError( "Must set non-zero positive nscasrcl under &SCALARS, since lscasrcl is set to true." )
            if (self.nscasrcl < 2) and (
                self.xSb == -1.0
                or self.ySb == -1.0
                or self.zSb == -1.0
                or self.xSe == -1.0
                or self.ySe == -1.0
                or self.zSe == -1.0
                or self.SSl == -1.0
                or self.sigSl == -1.0 ):
                raise ValueError("Must set appropriate xSb, ySb, zSb, xSe, ySe, zSe, SSl and sigSl under &INPS for a scalar line source.")
            src = np.zeros((self.nscasrcl, 8), dtype=float)
            if self.nscasrcl == 1:
                src[0, :] = [
                    float(self.xSb),
                    float(self.ySb),
                    float(self.zSb),
                    float(self.xSe),
                    float(self.ySe),
                    float(self.zSe),
                    float(self.SSl),
                    float(self.sigSl),
                ]
            self.sim.scasrcl = src
            if self.nscasrcl > 1 or self.nsv > 1:
                warnings.warn( "Manually set appropriate xSb, ySb, zSb, xSe, ySe, zSe, SSl and sigSl "
                               "for scalar source lines in scalarsourcel.inp. files",
                               stacklevel=2 )

    def write_scalarsources(self) -> None:
        """Write scalarsources.inp file."""
        if self.sim is None:
            raise ValueError("UDBase instance must be provided")
        
        if self.lscasrc or self.lscasrcl:
            if not hasattr(self.sim, "scasrcp") and not hasattr(self.sim, "scasrcl"):
                self.generate_scalarsources()
            for ii in range(1, self.nsv + 1):
                if self.lscasrc:
                    path = Path(self.path) / f"scalarsourcep.inp.{ii}.{self.expnr}"
                    if path.exists():
                        # Skip only this file; keep writing the remaining scalars.
                        warnings.warn(f"{path} already exists; NOT overwriting.", stacklevel=2)
                    else:
                        with path.open("w", encoding="ascii", newline="\n") as f:
                            f.write("# Scalar point source data\n")
                            f.write("#xS yS zS SS sigS\n")
                            for row in self.scasrcp:
                                f.write(" ".join(f"{val:-12.6f}" for val in row) + "\n")
                if self.lscasrcl:
                    path = Path(self.path) / f"scalarsourcel.inp.{ii}.{self.expnr}"
                    if path.exists():
                        warnings.warn(f"{path} already exists; NOT overwriting.", stacklevel=2)
                    else:
                        with path.open("w", encoding="ascii", newline="\n") as f:
                            f.write("# Scalar line source data\n")
                            f.write("#xSb ySb zSb xSe ySe zSe SS sigS\n")
                            for row in self.scasrcl:
                                f.write(" ".join(f"{val:-12.6f}" for val in row) + "\n")
            warnings.warn( "Ensure scalar sources do not intersect any building !! "
                           "Check by plotting the sources along with the geometry using prep.sim.vis.plot_scalar_source(). ", stacklevel=2 )

SPEC = SectionSpec(name="scalars", fields=FIELDS, defaults=DEFAULTS, section_cls=ScalarsSection)
