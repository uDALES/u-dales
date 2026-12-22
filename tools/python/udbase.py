"""
uDALES Post-Processing Module

Python implementation of the MATLAB udbase class for analyzing
uDALES simulation outputs.

Aug 2024, Maarten van Reeuwijk, Jingzi Huang. first version
Dec 2024, Maarten van Reeuwijk, Chris Wilson. added facet functionality.
Oct 2025, Maarten van Reeuwijk, Jingzi Huang, Dipanjan Majumdar. Major upgrade of facet functionality and tree handling.

Copyright (C) 2016- the uDALES Team.
"""
from __future__ import annotations

import numpy as np
import xarray as xr
import pandas as pd
import json
import operator
from pathlib import Path
from typing import Optional, Union, Dict, Any, List
import importlib.util
import warnings

import udstats
import udnetcdf
import udfacet
import udconfig
import udgrid
# Import UDGeom from the udgeom package
from udgeom import UDGeom
from udvis import UDVis, DEFAULT_BACKEND
from exceptions import DependencyError, DataFormatError
from udbase_inputs.reader import CaseInputs, COUNT_KEYS
from udbase_inputs.schema import file_name as nc_input_name
def _empty_2d(dtype: np.dtype) -> np.ndarray:
    return np.empty((0, 0), dtype=dtype)


class UDBase:
    """
    Post-processing class for uDALES simulations.
    
    This class provides methods to load and analyze uDALES simulation outputs,
    including field data, statistics, facet data, and geometry.
    
    Parameters
    ----------
    expnr : int or str
        Experiment number
    path : str or Path, optional
        Path to experiment directory. Defaults to current directory.
    load_geometry : bool, optional
        If True, load STL geometry when available.
    
    Examples
    --------
    >>> sim = UDBase(expnr=65, path='experiments/065')
    >>> u_field = sim.load_field('u')
    >>> stats = sim.load_stat_xyt('u')
    """
    
    def __init__(
        self,
        expnr: Union[int, str],
        path: Optional[Union[str, Path]] = None,
        load_geometry: bool = True,
        suppress_load_warnings: bool = False,
        backend: str = DEFAULT_BACKEND,
    ):
        """
        Initialize a UDBase instance.

        Parameters
        ----------
        expnr : int or str
            Experiment number. Converted to a zero-padded 3-digit string.
        path : str or Path, optional
            Path to the experiment directory. Defaults to current working directory.
            A leading "~" is expanded to the user's home directory.
        load_geometry : bool, optional
            If True, load STL geometry when available.
        suppress_load_warnings : bool, optional
            If True, suppress missing-file warnings during constructor loading.
        backend : {"plotly", "pyvista"}, default ``udvis.DEFAULT_BACKEND``
            Default rendering backend for the 3-D plots. Overridable per instance
            via ``sim.backend`` or per call via ``backend=``.

        Attributes
        ----------
        expnr : str
            Experiment number as a zero-padded string.
        path : Path
            Base path to the experiment directory.
        geom : UDGeom or None
            Loaded geometry instance when STL is present and load_geometry is True.
        facs : dict
            Facet data (e.g., area, typeid, normals) if available.
        factypes : dict
            Facet type properties if available.
        facsec : dict
            Facet section data if available.
        trees : ndarray or None
            Tree index data if available.

        Raises
        ------
        ImportError
            If trimesh is not installed.
        FileNotFoundError
            If the namoptions file is missing.
        RuntimeError
            If geometry loading fails when requested and STL is present.
        """

        if importlib.util.find_spec("trimesh") is None:
            raise DependencyError("trimesh is required for UDBase. Install with: pip install trimesh")

        # Store experiment number
        self.expnr = f"{int(expnr):03d}"
        
        # Set paths
        self.cpath = Path.cwd()
        # Tolerate a zero-arg callable passed as ``path``: one tutorial notebook
        # passes a bound ``.resolve`` method without parentheses (review finding
        # E3). The proper fix is in the notebooks; this guard only avoids a
        # crash and is kept until E3 lands.
        if callable(path):
            path = path()
        self.path = Path(path).expanduser() if path else self.cpath

        # NetCDF input files (udales.nc.inp, ...), read once; the loaders fall back to the
        # legacy text inputs when the file holding their data is absent.
        self._inputs = CaseInputs(self.path, self.expnr, self._warn_load)

        # Configurable filenames/prefixes that are ACTUALLY consumed to build
        # paths (by loaders here or by the udvis facade). The other "configurable
        # filename" attributes were removed as dead code (C14): loaders such as
        # load_field / load_fac_* / _load_solid_masks / _load_tree_data hardcode
        # their filenames, so those attributes were never read.
        self.fprof = "prof.inp"                    # load_prof
        self.flscale = "lscale.inp"                # load_lscale
        self.ffacets = "facets.inp"                # udvis error messages
        self.ffactypes = "factypes.inp"            # udvis error messages
        self.ffluid_boundary = "fluid_boundary"    # facsec loaders + error messages
        self.ffacet_sections = "facet_sections"    # facsec loaders + error messages

        # Load-time warning control
        self._suppress_load_warnings = suppress_load_warnings

        # Geometry is optional (load_geometry=False, or no STL present). Initialize
        # it unconditionally so __repr__ and the udvis methods can rely on the
        # attribute existing regardless of the loading path taken below.
        self.geom = None

        # File presence flags
        self._lfprof = True
        self._lfsolid = True
        self._lffacets = True
        self._lffactypes = True
        self._lffacetarea = True
        self._lffacet_sections = True
        self._lfgeom = True
        self._lftrees = True
        
        # Read namoptions file
        self._read_namoptions()

        # Load grid
        self._load_grid()
        
        # Load geometry if present (can be disabled for faster startup)
        if load_geometry:
            self._load_geometry(backend)
        
        # Load solid masks if present
        self._load_solid_masks()
        
        # Load facet data if present
        self._load_facet_data()
        
        # Load tree data if present
        self._load_tree_data()

        # Load vegetation data if present
        self._load_veg_data()

        # Visualization facade. `UDBase` owns the simulation state; `self.vis`
        # provides plotting methods on top of that state.
        self.vis = UDVis(self, backend=backend)

        # Comfort postprocessing uses this same loaded case state.
        from udcomf import UDComf
        self.comf = UDComf(self)

    @property
    def backend(self) -> str:
        """Default rendering backend for 3-D plots (``"plotly"`` or ``"pyvista"``).

        Settable after construction; changing it switches every subsequent
        ``sim.plot_*`` / ``sim.vis.*`` 3-D call without a per-call ``backend=``.
        """
        return self.vis.backend

    @backend.setter
    def backend(self, value: str) -> None:
        self.vis.backend = value
        # Keep the owned geometry's backend in sync so sim.geom.show() matches.
        # self.geom is always initialized in __init__ (None when not loaded).
        if self.geom is not None:
            self.geom.backend = value

    def _read_namoptions(self):
        """
        Read namoptions file and store all parameters as attributes.
        
        Parses the namoptions.XXX file and converts values:
        - .true./.false. -> bool
        - Numbers -> int or float
        - Strings -> str (with quotes removed)
        """
        filepath = self.path / f"namoptions.{self.expnr}"

        if not filepath.exists():
            raise FileNotFoundError(f"namoptions.{self.expnr} not found in {self.path}")

        # Pure parsing lives in udconfig; UDBase just applies the mapping.
        for key, val in udconfig.parse_namoptions(filepath).items():
            setattr(self, key, val)

        # Compute derived values
        if hasattr(self, 'xlen') and hasattr(self, 'itot'):
            self.dx = self.xlen / self.itot
        if hasattr(self, 'ylen') and hasattr(self, 'jtot'):
            self.dy = self.ylen / self.jtot

        # Deprecated counts (nsolpts_*, nbndpts_*, nfctsecs_*, ntrees, ntimedepsurf,
        # ntimedepnudge, nfcts, nnz, nfaclyrs, ntimedepsw, ntimedeplw) are no longer in
        # namoptions: take them from the input files.
        # Only the missing keys are computed; an unreadable source leaves its keys unset.
        # A source that cannot be read fails for every count it holds: warn once per source
        # and skip its remaining counts, but still take the counts of the other sources.
        failed = set()
        for key in COUNT_KEYS:
            if hasattr(self, key):
                continue
            if key == "ntrees":
                source = "veg"
            elif key in ("nfcts", "nnz"):
                source = "geometry"
            elif key == "nfaclyrs":
                source = "seb"
            elif key in ("ntimedepsw", "ntimedeplw"):
                source = "seb_forcing"
            elif key.startswith("ntimedep"):
                source = "udales_forcing"
            else:
                source = "udales"
            if source in failed:
                continue
            try:
                val = self._inputs.count(key, getattr(self, 'ktot', None))
            except (OSError, ValueError, EOFError) as exc:
                failed.add(source)
                self._warn_load(f"Cannot derive {key} (and the other counts from the {source} "
                                f"inputs) from the input files: {exc}")
                continue
            if val is not None:
                setattr(self, key, val)

    @staticmethod
    def read_matrix(filename, skiprows=1):
        """
        Python equivalent of MATLAB readmatrix function

        Parameters
        ----------
        filename : str or Path
            Path to the input file.
        skiprows : int
            Number of rows to skip at the beginning of the file.

        Returns
        -------
        numpy.ndarray
            Data as a NumPy array.
        """
        filename = Path(filename)

        ext = filename.suffix.lower()

        if ext in {'.xlsx', '.xls', '.xlsm'}:
            return pd.read_excel(filename, skiprows=skiprows, header=None).to_numpy()
        elif ext in {'.csv'}:
            return pd.read_csv(filename, skiprows=skiprows, header=None).to_numpy()
        elif ext in {'.txt', '.dat'}:
            # uDALES text matrices are whitespace-delimited. (Comma-first parsing
            # silently mis-read these as a single string column, because a
            # whitespace row has no commas and so raises no error to fall back on.)
            return pd.read_csv(filename, skiprows=skiprows, header=None, sep=r"\s+").to_numpy()
        else:
            try:
                # df = pd.read_csv(filename, skiprows=skiprows, header=None, sep=r"\s+", engine="python").to_numpy()
                return np.loadtxt(filename, skiprows=skiprows)
            except Exception as e:
                raise ValueError(f"Unsupported file type: {ext}") from e

    def _load_sparse_file(
        self,
        path: Path,
        *,
        skiprows: int = 0,
        dtype: np.dtype = float,
        min_cols: int | None = None,
        zero_based_cols: list[int] | None = None,
    ) -> np.ndarray:
        """Load a sparse text file with comments, returning a 2D array."""
        if not path.exists():
            return _empty_2d(dtype)
        rows = []
        with path.open("r", encoding="ascii", errors="ignore") as f:
            for _ in range(skiprows):
                next(f, None)
            for line in f:
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                parts = stripped.split()
                if min_cols is not None and len(parts) < min_cols:
                    raise ValueError(f"Expected at least {min_cols} columns in {path}")
                rows.append(parts)
        if not rows:
            return _empty_2d(dtype)
        arr = np.asarray(rows, dtype=dtype)
        if arr.ndim == 1:
            arr = arr.reshape(1, -1)
        if min_cols is not None and arr.shape[1] < min_cols:
            raise ValueError(f"Expected at least {min_cols} columns in {path}")
        if zero_based_cols:
            arr[:, zero_based_cols] -= 1
        return arr
    
    def _load_grid(self):
        """
        Load grid coordinates.
        
        Attempts to load from prof.inp.XXX file. If not present,
        generates uniform grid based on domain size and number of cells.
        """
        prof_file = self.path / f"prof.inp.{self.expnr}"
        try:
            nc_prof = self._inputs.prof()
        except (OSError, ValueError, KeyError, EOFError) as e:
            raise DataFormatError(
                f"Error loading udales.nc.inp.{self.expnr}: {e}. The file is present "
                f"but could not be read; it defines the stretched z-grid."
            ) from e

        if nc_prof is not None or prof_file.exists():
            # The file exists, so it is meant to define the grid. A parse or
            # grid-construction failure here would make every z-coordinate wrong;
            # raise instead of silently substituting a uniform grid. A genuinely
            # *missing* prof.inp (legitimate before preprocessing) is handled in
            # the else branch below and keeps the warn-and-continue fallback.
            try:
                # Load prof.inp - skip header lines
                data = nc_prof if nc_prof is not None else np.loadtxt(prof_file, skiprows=1)

                self.zt = data[:, 0]  # cell centres
                self.zm, self.dzt = udgrid.z_grid_from_profile(self.zt, self.zsize)

            except (ValueError, IndexError, AttributeError) as e:
                # ValueError: non-numeric content; IndexError: wrong shape (e.g. a
                # single column/row); AttributeError: missing zsize on self.
                src = f"udales.nc.inp.{self.expnr}" if nc_prof is not None else f"prof.inp.{self.expnr}"
                raise DataFormatError(
                    f"Error loading {src}: {e}. The file is present "
                    f"but could not be parsed into a valid stretched z-grid."
                ) from e
        else:
            self._warn_load(f"prof.inp.{self.expnr} not found. Assuming equidistant grid.")
            self._lfprof = False
            self._generate_uniform_zgrid()
        
        self.xm, self.xt, self.ym, self.yt = udgrid.horizontal_grid(
            self.itot, self.dx, self.jtot, self.dy
        )

    def _generate_uniform_zgrid(self):
        """Generate uniform z-grid when prof.inp is not available."""
        if hasattr(self, 'zsize') and hasattr(self, 'ktot'):
            self.zm, self.zt, self.dzt = udgrid.uniform_z_grid(self.zsize, self.ktot)
        else:
            self._warn_load("Cannot generate z-grid: zsize or ktot not found in namoptions")

    def _warn_load(self, message: str) -> None:
        """Emit a non-fatal load diagnostic (a missing optional input file).

        Routed through ``warnings.warn`` so callers can capture or filter it,
        rather than printing to stderr. Honoured only when load warnings are not
        suppressed for this instance.
        """
        if self._suppress_load_warnings:
            return
        warnings.warn(message, stacklevel=2)
    
    def _load_geometry(self, backend: str = DEFAULT_BACKEND):
        """Load STL geometry file if present, on the given rendering backend."""
        if hasattr(self, 'stl_file'):
            stl_path = self.path / self.stl_file
            if stl_path.exists():
                try:
                    self.geom = UDGeom(self.path, backend=backend)
                    self.geom.load(self.stl_file)
                except Exception as e:
                    raise RuntimeError(f"Error loading geometry from {stl_path}: {e}") from e
            else:
                raise FileNotFoundError(f"STL file not found: {stl_path}")
        else:
            self.geom = None
    
    def _load_solid_masks(self):
        """Load solid point arrays for u, v, w, c grids."""
        for grid_type in ['u', 'v', 'w', 'c']:
            solid_file = self.path / f"solid_{grid_type}.txt"
            try:
                ibm = self._inputs.ibm(grid_type)
            except (OSError, ValueError, KeyError, EOFError) as exc:
                self._warn_load(f"Cannot read /ibm/{grid_type} of udales.nc.inp.{self.expnr}: "
                                f"{exc}. Solid mask not loaded.")
                continue

            if ibm is not None and "solid" in ibm or solid_file.exists():
                try:
                    if ibm is not None and "solid" in ibm:
                        indices = ibm["solid"].astype(int) - 1
                    else:
                        indices = self._load_sparse_file(
                            solid_file,
                            skiprows=1,
                            dtype=int,
                            min_cols=3,
                            zero_based_cols=[0, 1, 2],
                        )

                    mask = np.zeros((self.itot, self.jtot, self.ktot), dtype=bool)
                    if indices.size:
                        mask[indices[:, 0], indices[:, 1], indices[:, 2]] = True
                    
                    # Store as attribute (Su, Sv, Sw, Sc)
                    setattr(self, f'S{grid_type}', mask)
                    
                except Exception as e:
                    warnings.warn(f"Error loading solid_{grid_type}.txt: {e}")
                    setattr(self, f'S{grid_type}', None)
                    self._lfsolid = False
            else:
                self._warn_load(f"solid_{grid_type}.txt not found. IBM solid mask not loaded.")
                setattr(self, f'S{grid_type}', None)
                self._lfsolid = False
    
    def _load_facet_data(self):
        """Load facet information from NetCDF inputs if present, else legacy text files."""
        self.facs = {}
        self.factypes = {}
        self._lffacetarea = True
        self._lffacets = True
        self._lffactypes = True
        self._lffacet_sections = True

        nc_fac = None
        nc_fac_failed = False
        try:
            nc_fac = self._inputs.facets()
        except (OSError, ValueError, KeyError, EOFError) as exc:
            self._warn_load(f"Cannot read {nc_input_name('geometry', self.expnr)}: {exc}.")
            nc_fac_failed = True

        # Load facet areas
        facetarea_file = self.path / f"facetarea.inp.{self.expnr}"
        if nc_fac is not None and "faca" in nc_fac:
            self.facs['area'] = nc_fac["faca"].astype(float)
        elif not nc_fac_failed and facetarea_file.exists():
            try:
                # ndmin=1 keeps a single-facet file a 1-D (n_facets,) vector
                # rather than a 0-D scalar (which breaks len()/indexing).
                self.facs['area'] = np.loadtxt(facetarea_file, skiprows=1, ndmin=1)
            except Exception as e:
                warnings.warn(f"Error loading facetarea.inp.{self.expnr}: {e}")
                self._lffacetarea = False
        else:
            if not nc_fac_failed:
                self._warn_load(f"facetarea.inp.{self.expnr} not found.")
            self._lffacetarea = False

        # Load facet types and normals
        facets_file = self.path / f"facets.inp.{self.expnr}"
        if nc_fac is not None:
            self.facs['typeid'] = nc_fac["facets"].astype(int)
            self.facs['normals'] = nc_fac["facnorm"].astype(float)
        elif not nc_fac_failed and facets_file.exists():
            try:
                # ndmin=2 keeps a single-facet file a (1, ncols) matrix so the
                # column indexing below works instead of raising IndexError.
                data = np.loadtxt(facets_file, skiprows=1, ndmin=2)
                self.facs['typeid'] = data[:, 0].astype(int)
                self.facs['normals'] = data[:, 1:4]  # Surface normals
            except Exception as e:
                warnings.warn(f"Error loading facets.inp.{self.expnr}: {e}")
                self._lffacets = False
        else:
            if not nc_fac_failed:
                self._warn_load(f"facets.inp.{self.expnr} not found.")
            self._lffacets = False

        # Load facet type properties
        nc_mat = None
        nc_mat_failed = False
        try:
            nc_mat = self._inputs.materials()
        except (OSError, ValueError, KeyError, EOFError) as exc:
            self._warn_load(f"Cannot read {nc_input_name('seb', self.expnr)}: {exc}.")
            nc_mat_failed = True

        factypes_file = self.path / f"factypes.inp.{self.expnr}"
        if nc_mat is not None:
            nlayers = nc_mat["nlayers"]
            if len(nlayers) == 0:
                raise DataFormatError(
                    f"{nc_input_name('seb', self.expnr)} contains no material rows; "
                    f"expected at least one wall-type definition."
                )
            L = int(nlayers[0])
            if not np.all(nlayers == L):
                raise DataFormatError(
                    f"{nc_input_name('seb', self.expnr)} has non-uniform nlayers "
                    f"{nlayers.tolist()}; uniform nlayers required."
                )
            self.nfaclyrs = L
            n_mat = len(nlayers)
            self.factypes['id'] = nc_mat["material_id"].astype(int)
            self.factypes['lGR'] = nc_mat["faclGR"].astype(bool)
            self.factypes['z0'] = nc_mat["facz0"].astype(float)
            self.factypes['z0h'] = nc_mat["facz0h"].astype(float)
            self.factypes['al'] = nc_mat["facalb"].astype(float)
            self.factypes['em'] = nc_mat["facem"].astype(float)
            self.factypes['d'] = nc_mat["facd"].astype(float).reshape(n_mat, L)
            self.factypes['C'] = nc_mat["faccp"].astype(float).reshape(n_mat, L)
            self.factypes['lam'] = nc_mat["faclam"].astype(float).reshape(n_mat, L)
            self.factypes['k'] = nc_mat["fackappa"].astype(float).reshape(n_mat, L + 1)
            self.factypes['name'] = list(nc_mat["material_name"])
        elif not nc_mat_failed and factypes_file.exists():
            try:
                # ndmin=2 keeps a single-walltype file a (1, ncols) matrix so the
                # column indexing below works instead of raising IndexError.
                data = np.loadtxt(factypes_file, skiprows=3, ndmin=2)
            except Exception as e:
                warnings.warn(f"Error loading factypes.inp.{self.expnr}: {e}")
                self._lffactypes = False
            else:
                if hasattr(self, 'nfaclyrs'):
                    nfaclyrs_source = "read from namoptions"
                else:
                    self.nfaclyrs = 3  # Default
                    nfaclyrs_source = "guessed default; not in namoptions"

                # The factypes row layout is: 6 leading columns (wallid, lGR, z0,
                # z0h, al, em), then per-layer blocks d(k), C(k), l(k) and k(k+1),
                # i.e. 6 + 4*nfaclyrs + 1 columns. numpy slicing silently returns
                # the wrong physical columns when the file's layer count differs
                # from nfaclyrs, so validate the width and raise on mismatch
                # rather than corrupting the material properties fed to load_seb.
                if data.size == 0:
                    # A header-only file yields an empty array (e.g. shape
                    # (0, 1)) whose column count is meaningless; report the
                    # real problem rather than a spurious width mismatch.
                    raise DataFormatError(
                        f"factypes.inp.{self.expnr} contains no data rows; "
                        f"expected at least one wall-type definition."
                    )

                expected_cols = 6 + 4 * self.nfaclyrs + 1
                actual_cols = data.shape[1]
                if actual_cols != expected_cols:
                    raise DataFormatError(
                        f"factypes.inp.{self.expnr} has {actual_cols} columns but "
                        f"{expected_cols} were expected for nfaclyrs={self.nfaclyrs} "
                        f"({nfaclyrs_source}); expected width = 6 + 4*nfaclyrs + 1. "
                        f"The file's layer count does not match nfaclyrs, so the "
                        f"material properties would be mis-sliced."
                    )

                self.factypes['id'] = data[:, 0].astype(int)
                self.factypes['lGR'] = data[:, 1].astype(bool)
                self.factypes['z0'] = data[:, 2]
                self.factypes['z0h'] = data[:, 3]
                self.factypes['al'] = data[:, 4]  # Albedo
                self.factypes['em'] = data[:, 5]  # Emissivity
                self.factypes['d'] = data[:, 6:6 + self.nfaclyrs]  # Layer thicknesses
                self.factypes['C'] = data[:, 6 + self.nfaclyrs:6 + 2 * self.nfaclyrs]  # Heat capacity
                self.factypes['lam'] = data[:, 6 + 2 * self.nfaclyrs:6 + 3 * self.nfaclyrs + 1]  # Conductivity

                # Add names for common wall types
                wall_names = {
                    0: "Default dummy",
                    -1: "Asphalt floor",
                    -101: "Concrete bounding wall",
                    1: "Concrete",
                    2: "Brick",
                    3: "Stone",
                    4: "Painted wood",
                    11: "Green 1",
                    12: "Green 2"
                }

                self.factypes['name'] = [
                    wall_names.get(int(id_), f"Custom walltype {int(id_)}")
                    for id_ in self.factypes['id']
                ]
        else:
            if not nc_mat_failed:
                self._warn_load(f"factypes.inp.{self.expnr} not found.")
            self._lffactypes = False

        # Load facet sections
        self._load_facet_sections()
    
    def _facsec_arrays(self, grid_type):
        """``(sections (n, 4) float, fluid boundary (m, 3) int 0-based)`` of one grid.

        Read from udales.nc.inp /ibm/<x> when it holds them, else from the text files.
        """
        nc = self._inputs.sections(grid_type)
        if nc is not None:
            return nc[0], nc[1].astype(int) - 1
        facsec = self._load_sparse_file(self.path / f"{self.ffacet_sections}_{grid_type}.txt",
                                        skiprows=1, dtype=float, min_cols=4)
        fluid = self._load_sparse_file(self.path / f"{self.ffluid_boundary}_{grid_type}.txt",
                                       skiprows=1, dtype=int, min_cols=3,
                                       zero_based_cols=[0, 1, 2])
        return facsec, fluid

    def _load_facet_sections(self):
        """Load facet section information for u, v, w, c grids."""
        self.facsec = {}

        for grid_type in ['u', 'v', 'w', 'c']:
            facsec_file = self.path / f"facet_sections_{grid_type}.txt"
            fluid_boundary_file = self.path / f"fluid_boundary_{grid_type}.txt"
            try:
                nc = self._inputs.sections(grid_type) is not None
            except (OSError, ValueError, KeyError, EOFError) as exc:
                self._warn_load(f"Cannot read /ibm/{grid_type} of udales.nc.inp.{self.expnr}: "
                                f"{exc}. Facet sections not loaded.")
                continue

            if nc or (facsec_file.exists() and fluid_boundary_file.exists()):
                try:
                    facsec_data, fluid_boundary = self._facsec_arrays(grid_type)
                    if facsec_data.size == 0:
                        # Empty file is valid — this grid type has no face intersections.
                        continue
                    
                    # Store in structure
                    self.facsec[grid_type] = {
                        'facid': facsec_data[:, 0].astype(int) - 1,
                        'area': facsec_data[:, 1],
                        'locs': fluid_boundary[facsec_data[:, 2].astype(int) - 1, :].astype(int),
                        'distance': facsec_data[:, 3]
                    }
                    
                except Exception as e:
                    warnings.warn(f"Error loading facet_sections_{grid_type}.txt: {e}")
                    self._lffacet_sections = False
            else:
                self._warn_load(f"facet_sections_{grid_type}.txt or fluid_boundary_{grid_type}.txt not found.")
                self._lffacet_sections = False
    
    def _load_tree_data(self):
        """Load tree bounding-box indices from ``trees.inp.<expnr>`` if present.

        Format: one or more ``#`` comment/header lines, then one integer row per
        tree. Each data row is the bounding box ``il iu jl ju kl ku`` in 1-based
        grid indices; an optional leading ``tree_n`` column (as in the header) is
        dropped. Stored 0-based in ``self.trees`` with shape ``(n_trees, 6)`` (an
        empty ``(0, 6)`` array when the file has no tree rows).
        """
        trees_file = self.path / f"trees.inp.{self.expnr}"

        if not trees_file.exists():
            self._warn_load(f"trees.inp.{self.expnr} not found.")
            self._lftrees = False
            self.trees = None
            return

        try:
            # comments="#" skips any number of header lines, so the loader does
            # not depend on a fixed header row count. A header-only file is a
            # valid "no trees" case, so silence numpy's empty-input warning.
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="loadtxt: input contained no data")
                raw = np.loadtxt(trees_file, comments="#", dtype=int, ndmin=2)
        except ValueError as e:
            warnings.warn(f"Error loading trees.inp.{self.expnr}: {e}")
            self._lftrees = False
            self.trees = None
            return

        if raw.size == 0:
            self.trees = np.empty((0, 6), dtype=int)
            self._lftrees = True
            return

        # The header names 7 columns (tree_n + 6 box indices) but the tree index
        # is redundant; accept files with or without it.
        if raw.shape[1] == 7:
            raw = raw[:, 1:]
        self.trees = raw - 1  # file is 1-based; store 0-based
        self._lftrees = True

    def _load_veg_data(self):
        """Load vegetation sparse data if present."""
        points_path = self.path / f"veg.inp.{self.expnr}"
        params_path = self.path / f"veg_params.inp.{self.expnr}"

        try:
            nc_veg = self._inputs.veg()
        except (OSError, ValueError, KeyError, EOFError) as exc:
            warnings.warn(f"Error loading vegetation data: veg.nc.inp.{self.expnr}: {exc}")
            self.veg = None
            return

        if nc_veg is None and (not points_path.exists() or not params_path.exists()):
            self._warn_load(f"veg.inp.{self.expnr} or veg_params.inp.{self.expnr} not found. Vegetation not loaded.")
            self.veg = None
            return

        try:
            self.load_veg(zero_based=True, cache=True)
        except Exception as exc:
            warnings.warn(f"Error loading vegetation data: {exc}")
            self.veg = None

    def load_veg(self, *, zero_based: bool = True, cache: bool = True) -> Dict[str, Any]:
        """Load vegetation sparse points and parameters.

        ``cache=False`` skips the ``self.veg`` cache only; veg.nc.inp, once read, is not
        re-read within this instance.
        """
        # The cache stores a single variant keyed by the indexing convention it
        # was loaded with; a request for the other convention must not return
        # the cached one.
        if (
            cache
            and getattr(self, "veg", None) is not None
            and getattr(self, "_veg_zero_based", None) == zero_based
        ):
            return self.veg

        points_path = self.path / f"veg.inp.{self.expnr}"
        params_path = self.path / f"veg_params.inp.{self.expnr}"
        point_cols = [0, 1, 2] if zero_based else None
        nc_veg = self._inputs.veg()
        if nc_veg is not None:
            points = nc_veg[0].astype(int)
            if zero_based:
                points -= 1
            p = nc_veg[1]
            params = np.column_stack([p[k] for k in p]).astype(float) if len(points) else _empty_2d(float)
            if not len(points):
                points = _empty_2d(int)
        else:
            points = self._load_sparse_file(
                points_path,
                dtype=int,
                min_cols=3,
                zero_based_cols=point_cols,
            )
            params = self._load_sparse_file(
                params_path,
                dtype=float,
                min_cols=7,
            )

        if points.size == 0 and params.size == 0:
            veg = {
                "points": np.empty((0, 3), dtype=int),
                "params": {
                    "id": np.empty((0,), dtype=int),
                    "lad": np.empty((0,), dtype=float),
                    "cd": np.empty((0,), dtype=float),
                    "ud": np.empty((0,), dtype=float),
                    "dec": np.empty((0,), dtype=float),
                    "lsize": np.empty((0,), dtype=float),
                    "r_s": np.empty((0,), dtype=float),
                },
            }
            if cache:
                self.veg = veg
                self._veg_zero_based = zero_based
            return veg

        if points.size == 0 or params.size == 0:
            raise ValueError("veg.inp and veg_params.inp must both be present and non-empty")

        points = points[:, :3].astype(int, copy=False)
        params = params[:, :7]
        if len(points) != len(params):
            raise ValueError(
                f"veg.inp.{self.expnr} has {len(points)} points but veg_params has {len(params)} rows"
            )

        veg = {
            "points": points,
            "params": {
                "id": params[:, 0].astype(int),
                "lad": params[:, 1],
                "cd": params[:, 2],
                "ud": params[:, 3],
                "dec": params[:, 4],
                "lsize": params[:, 5],
                "r_s": params[:, 6],
            },
        }
        if cache:
            self.veg = veg
            self._veg_zero_based = zero_based
        return veg

    def load_scalar_sources(self) -> Dict[str, Dict[int, np.ndarray]]:
        """Load scalar point and line source files."""
        sources: Dict[str, Dict[int, np.ndarray]] = {"point": {}, "line": {}}

        for ii in range(1, self.nsv + 1):
            if self.lscasrc:
                path = self.path / f"scalarsourcep.inp.{ii}.{self.expnr}"
                if path.exists():
                    try:
                        sources["point"][ii] = np.atleast_2d(np.loadtxt(path, skiprows=2))
                    except Exception as e:
                        warnings.warn(f"Error loading {path.name}: {e}")
                else:
                    self._warn_load(f"{path.name} not found.")

            if self.lscasrcl:
                path = self.path / f"scalarsourcel.inp.{ii}.{self.expnr}"
                if path.exists():
                    try:
                        sources["line"][ii] = np.atleast_2d(np.loadtxt(path, skiprows=2))
                    except Exception as e:
                        warnings.warn(f"Error loading {path.name}: {e}")
                else:
                    self._warn_load(f"{path.name} not found.")

        return sources
    
    def _summary_lines(self):
        """Concise header lines shared by ``__repr__`` and :meth:`describe`."""
        info = [
            f"UDBase(expnr='{self.expnr}')",
            f"  path: {self.path}",
        ]

        if hasattr(self, 'itot'):
            info.append(f"  grid: {self.itot} x {self.jtot} x {self.ktot}")

        if hasattr(self, 'xlen'):
            info.append(f"  domain: {self.xlen} x {self.ylen} x {self.zsize}")

        if self.geom is not None:
            info.append(f"  geometry: loaded")

        if hasattr(self, 'nfcts'):
            info.append(f"  facets: {self.nfcts}")

        return info

    def __repr__(self):
        """Concise one-block summary (grid, domain, geometry, facets).

        The full per-attribute dump — every scalar namoptions parameter and
        array — was hundreds of lines in a notebook cell; it now lives in
        :meth:`describe`.
        """
        info = self._summary_lines()
        info.append("  (call .describe() for the full attribute listing)")
        return "\n".join(info)

    def describe(self) -> str:
        """Full attribute listing: the concise summary plus every scalar
        namoptions parameter, array shape, and path stored on the instance.

        Returns
        -------
        str
            Multi-line description. This is the verbose dump that ``__repr__``
            used to produce; use it explicitly when you want everything.
        """
        info = self._summary_lines()

        scalar_types = (int, float, bool, str, np.integer, np.floating)
        if self.__dict__:
            for key, val in sorted(self.__dict__.items()):
                if isinstance(val, scalar_types):
                    info.append(f"  {key}: {val}")
                elif isinstance(val, np.ndarray):
                    info.append(f"  {key}: ndarray[{val.dtype}] shape={val.shape}")
                elif isinstance(val, Path):
                    info.append(f"  {key}: {val}")
                else:
                    info.append(f"  {key}: {type(val).__name__}")

        return "\n".join(info)
    
    # ===== Data Loading Methods =====

    def load_prof(self) -> np.ndarray:
        """
        Load information from prof.inp file.
        
        Returns
        -------
        ndarray
            Profile data from prof.inp file
            
        Raises
        ------
        FileNotFoundError
            If prof.inp file does not exist
            
        Examples
        --------
        >>> prof_data = sim.load_prof()
        """
        nc_prof = self._inputs.prof()
        if nc_prof is not None:
            return nc_prof
        fpath = self.path / f"{self.fprof}.{self.expnr}"
        if not fpath.exists():
            raise FileNotFoundError(f"Profile file not found: {fpath}") 
        return np.loadtxt(fpath, skiprows=2)
    
    def load_lscale(self) -> np.ndarray:
        """
        Load information from lscale.inp file.

        Returns
        -------
        ndarray, shape (ktot, 10)
            Columns: z, uq, vq, pqx, pqy, wfls, dqtdxls, dqtdyls, dqtdtls, dthlrad

        Raises
        ------
        FileNotFoundError
            If lscale.inp file does not exist
        """
        try:
            zt = self.load_prof()[:, 0]
        except FileNotFoundError:
            zt = None
        nc_lscale = self._inputs.lscale(zt)
        if nc_lscale is not None:
            return nc_lscale
        fpath = self.path / f"{self.flscale}.{self.expnr}"
        if not fpath.exists():
            raise FileNotFoundError(f"Large-scale forcing file not found: {fpath}")
        return np.loadtxt(fpath, skiprows=2)
    
    def load_field(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load 3D instantaneous field data.
        
        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_field()  # Display available variables
        >>> u = sim.load_field('u')  # Returns numpy array
        >>> print(u.shape)
        """
        filename = self.path / f"ins_field.{self.expnr}.nc"
        return self._load_ncdata(filename, var)
    
    def load_stat_xyt(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load slab-averaged (xy-plane) statistics.
        
        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_stat_xyt()  # Display available variables
        >>> u_avg = sim.load_stat_xyt('u')  # Returns numpy array
        """
        filename = self.path / f"stats_xyt.{self.expnr}.nc"
        return self._load_ncdata(filename, var)
    
    def load_stat_t(
        self, var: Optional[str] = None, *, time_index: Optional[int] = None,
        vertical_indices: Optional[List[int]] = None,
    ) -> Union[xr.Dataset, np.ndarray]:
        """
        Load time-averaged 3D statistics.
        
        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_stat_t()  # Display available variables
        >>> u_tavg = sim.load_stat_t('u')  # Returns numpy array
        """
        filename = self.path / f"stats_t.{self.expnr}.nc"
        return self._load_ncdata(filename, var, time_index=time_index,
                                 vertical_indices=vertical_indices)

    def load_stat_tslice(
        self, plane: str, var: Optional[str] = None, *, time_index: Optional[int] = None,
        vertical_indices: Optional[List[int]] = None,
    ) -> Union[xr.Dataset, np.ndarray]:
        """
        Load time-averaged statistics on the selected planes.

        Reads ``stats_tislice``, ``stats_tjslice`` or ``stats_tkslice``: the
        ``stats_t`` quantities averaged over ``tstatsdump`` on the planes given
        by ``islice``, ``jslice`` or ``kslice`` in the namelist. The slice
        dimension holds the plane positions.

        Parameters
        ----------
        plane : str
            Slice plane: 'i', 'j', or 'k' for yz-, xz- or xy-planes.
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        time_index : int, optional
            Select a single averaging record before loading ``var``.
        vertical_indices : list of int, optional
            Select zero-based ``zt`` levels before loading ``var``.

        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.

        Examples
        --------
        >>> sim.load_stat_tslice('k')  # Display available variables
        >>> u = sim.load_stat_tslice('k', 'u', time_index=0)  # first averaging record
        """
        if plane not in ['i', 'j', 'k']:
            raise ValueError("plane must be 'i', 'j', or 'k'")

        filename = self.path / f"stats_t{plane}slice.{self.expnr}.nc"
        return self._load_ncdata(filename, var, time_index=time_index,
                                 vertical_indices=vertical_indices)

    def load_stat_tkslice(
        self, var: Optional[str] = None, *, time_index: Optional[int] = None,
        vertical_indices: Optional[List[int]] = None,
    ) -> Union[xr.Dataset, np.ndarray]:
        """Load time-averaged horizontal slices; same as ``load_stat_tslice('k', ...)``."""
        return self.load_stat_tslice('k', var, time_index=time_index,
                                     vertical_indices=vertical_indices)

    def load_stat_yt(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load y- and time-averaged statistics.

        Reads ``stats_yt``: the (x, z) fields averaged along y and over
        ``tstatsdump``.

        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.

        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.

        Examples
        --------
        >>> sim.load_stat_yt()  # Display available variables
        >>> u = sim.load_stat_yt('u')  # Returns numpy array
        """
        filename = self.path / f"stats_yt.{self.expnr}.nc"
        return self._load_ncdata(filename, var)

    def load_stat_y(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load instantaneous y-averaged statistics.

        Reads ``stats_y``: the (x, z) fields averaged along y, written every
        ``tsample`` without time averaging.

        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.

        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.

        Examples
        --------
        >>> sim.load_stat_y()  # Display available variables
        >>> u = sim.load_stat_y('u')  # Returns numpy array
        """
        filename = self.path / f"stats_y.{self.expnr}.nc"
        return self._load_ncdata(filename, var)

    def load_stat_xy(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load instantaneous slab-averaged (xy-plane) statistics.

        Reads ``stats_xy``: the vertical profiles averaged over x and y,
        written every ``tsample`` without time averaging.

        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.

        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.

        Examples
        --------
        >>> sim.load_stat_xy()  # Display available variables
        >>> u = sim.load_stat_xy('u')  # Returns numpy array
        """
        filename = self.path / f"stats_xy.{self.expnr}.nc"
        return self._load_ncdata(filename, var)

    def load_stat_tree(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load time-averaged statistics of tree source terms.
        
        Retrieves tree drag, heat, and moisture source terms from the stats_tree file.
        
        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_stat_tree()  # Display available variables
        >>> tree_drag = sim.load_stat_tree('tr_u')  # Returns numpy array
        """
        filename = self.path / f"stats_tree.{self.expnr}.nc"
        return self._load_ncdata(filename, var)
    
    def load_slice(self, plane: str, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load 2D slice data.
        
        Parameters
        ----------
        plane : str
            Slice plane: 'i', 'j', or 'k' for x, y, or z slices
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_slice('k')  # Display available variables in horizontal slice
        >>> u_slice = sim.load_slice('k', 'u')  # Returns numpy array
        """
        if plane not in ['i', 'j', 'k']:
            raise ValueError("plane must be 'i', 'j', or 'k'")
        
        filename = self.path / f"ins_{plane}slice.{self.expnr}.nc"
        return self._load_ncdata(filename, var)
    
    def load_probe(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load instantaneous time series at the probe points.

        Reads ``ins_probe``: the ``probevars`` quantities at the ``nprobe``
        points of ``probe.inp.<expnr>``, written every ``tinstantdump``.
        Arrays are returned as ``(point, time)``; the point coordinates are the
        variables ``xt``, ``yt`` and ``zt`` with shape ``(point,)``.

        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.

        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.

        Examples
        --------
        >>> sim.load_probe()  # Display available variables
        >>> u = sim.load_probe('u')  # (point, time)
        >>> z = sim.load_probe('zt')  # probe heights
        """
        filename = self.path / f"ins_probe.{self.expnr}.nc"
        return self._load_ncdata(filename, var)

    def _load_ncdata(
        self, filename: Path, var: Optional[str], *, time_index: Optional[int] = None,
        vertical_indices: Optional[List[int]] = None,
    ) -> Union[xr.Dataset, np.ndarray]:
        """Load NetCDF data (thin wrapper over :func:`udnetcdf.load_ncdata`)."""
        return udnetcdf.load_ncdata(filename, var, time_index=time_index,
                                    vertical_indices=vertical_indices)

    def _load_nc_vars(self, filename: Path, names: List[str]) -> Dict[str, np.ndarray]:
        """Load several variables from one NetCDF file in a single open.

        Each variable is returned as a numpy array reversed to the MATLAB
        (column-major) dimension convention — identical to what
        :func:`udnetcdf.load_ncdata` returns per variable — but the file is
        opened only once instead of once per variable. Used by
        :meth:`load_seb`, which otherwise re-opened ``facEB``/``facT`` for every
        term.
        """
        if not filename.exists():
            raise FileNotFoundError(f"File not found: {filename}")

        out: Dict[str, np.ndarray] = {}
        with xr.open_dataset(filename) as ds:
            for name in names:
                if name not in ds.data_vars:
                    raise KeyError(f"Variable '{name}' not found in {filename.name}")
                data_var = ds[name]
                if len(data_var.dims) >= 2:
                    data_var = data_var.transpose(*reversed(data_var.dims))
                out[name] = data_var.values
        return out
    
    # ===== Facet Data Loading Methods =====
    
    def load_fac_momentum(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load facet momentum data (pressure and shear stress).
        
        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_fac_momentum()  # Display available variables
        >>> pressure = sim.load_fac_momentum('pres')  # Returns numpy array
        """
        filename = self.path / f"fac.{self.expnr}.nc"
        return self._load_ncdata(filename, var)
    
    def load_fac_eb(
        self, var: Optional[str] = None, *, time_index: Optional[int] = None
    ) -> Union[xr.Dataset, np.ndarray]:
        """
        Load facet surface energy balance data.
        
        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        time_index : int, optional
            Read only one time record of ``var``. Keeps large facet series out of memory.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_fac_eb()  # Display available variables
        >>> H = sim.load_fac_eb('hf')  # Sensible heat flux - Returns numpy array
        >>> K = sim.load_fac_eb('netsw')  # Net shortwave - Returns numpy array
        """
        filename = self.path / f"facEB.{self.expnr}.nc"
        return self._load_ncdata(filename, var, time_index=time_index)
    
    def load_fac_temperature(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """
        Load facet temperature data.
        
        Parameters
        ----------
        var : str, optional
            Variable name to load. If None, displays available variables and returns full dataset.
        
        Returns
        -------
        xarray.Dataset or numpy.ndarray
            Full dataset if var is None (for browsing), otherwise numpy array of the requested variable.
        
        Examples
        --------
        >>> sim.load_fac_temperature()  # Display available variables
        >>> T = sim.load_fac_temperature('T')  # Temperature in layers - Returns numpy array
        >>> dTdz = sim.load_fac_temperature('dTdz')  # Temperature gradient - Returns numpy array
        """
        filename = self.path / f"facT.{self.expnr}.nc"
        return self._load_ncdata(filename, var)
    
    def load_sdir(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """Load the facet direct-shortwave archive (Sdir and tSP)."""
        return self._load_ncdata(self.path / "Sdir.nc", var)

    def load_shortwave_forcing(self, var: Optional[str] = None) -> Union[xr.Dataset, np.ndarray]:
        """Load atmospheric DNI and diffuse sky irradiance saved by preprocessing."""
        return self._load_ncdata(self.path / f"shortwave_forcing.{self.expnr}.nc", var)

    def load_timedepsw(
        self, *, facet_indices: Optional[np.ndarray] = None, time_index: Optional[int] = None
    ) -> Dict[str, np.ndarray]:
        """Read facet net shortwave forcing, optionally selecting facets and time.

        Prefers ``seb_forcing.nc.inp.<expnr>`` (using direct NetCDF slicing so a single
        timestamp or facet subset is read without scanning the full series), falling back
        to legacy ``timedepsw.inp.<expnr>`` when the NetCDF file or group is absent.
        """
        nc = self._inputs.timedepsw(facet_indices=facet_indices, time_index=time_index)
        if nc is not None:
            nc_path = self.path / nc_input_name("seb_forcing", self.expnr)
            times = nc["time"]
            vals = nc["netsw"]
            if time_index is None:
                if times.size == 0 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
                    raise DataFormatError(f"Invalid time axis in {nc_path}")
            elif not np.isfinite(times):
                raise DataFormatError(f"Invalid time value in {nc_path}")
            if not np.isfinite(vals).all():
                raise DataFormatError(f"Non-finite netsw values in {nc_path}")
            if facet_indices is None and hasattr(self, "nfcts") and vals.shape[0] != int(self.nfcts):
                raise DataFormatError(f"timedepsw has {vals.shape[0]} facets; expected {self.nfcts}")
            return nc

        path = self.path / f"timedepsw.inp.{self.expnr}"
        selected = None
        if facet_indices is not None:
            selected = np.atleast_1d(np.asarray(facet_indices))
            if not np.issubdtype(selected.dtype, np.integer):
                raise TypeError("facet_indices must contain integers")
            if np.any(selected < 0) or len(np.unique(selected)) != len(selected):
                raise ValueError("facet_indices must be unique, nonnegative zero-based indices")
            if hasattr(self, "nfcts") and np.any(selected >= int(self.nfcts)):
                raise IndexError("facet_indices exceed nfcts")

        with path.open("r", encoding="ascii") as handle:
            handle.readline()  # header
            times = np.fromstring(handle.readline(), sep=" ")
            if times.size == 0 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
                raise DataFormatError(f"Invalid time row in {path}")
            if time_index is not None:
                time_index = operator.index(time_index)
            if time_index is not None and not 0 <= time_index < len(times):
                raise IndexError(f"timedepsw time index {time_index} outside 0..{len(times) - 1}")

            rows = [] if selected is None else [None] * len(selected)
            positions = None if selected is None else {int(row): pos for pos, row in enumerate(selected)}
            count = 0
            for count, line in enumerate(handle, start=1):
                row = count - 1
                if positions is not None and row not in positions:
                    continue
                values = np.fromstring(line, sep=" ")
                if len(values) != len(times) or not np.isfinite(values).all():
                    raise DataFormatError(f"Invalid facet row {row} in {path}")
                value = values if time_index is None else values[time_index]
                if positions is None:
                    rows.append(value)
                else:
                    rows[positions[row]] = value

        if hasattr(self, "nfcts") and count != int(self.nfcts):
            raise DataFormatError(f"timedepsw has {count} facets; expected {self.nfcts}")
        if selected is not None and any(value is None for value in rows):
            raise IndexError("facet_indices exceed the number of timedepsw rows")
        values = np.asarray(rows, dtype=float)
        if time_index is None and not len(rows):
            values = values.reshape(0, len(times))
        return {"time": times if time_index is None else times[time_index], "netsw": values}

    def load_timedeplw(self) -> Dict[str, np.ndarray]:
        """Load the two-column sky-longwave forcing series (seconds, W m-2)."""
        nc = self._inputs.timedeplw()
        if nc is not None:
            nc_path = self.path / nc_input_name("seb_forcing", self.expnr)
            times, sky = nc["time"], nc["skyLW"]
            if (times.size == 0 or times.shape != sky.shape
                    or not np.isfinite(times).all() or not np.isfinite(sky).all()
                    or np.any(np.diff(times) <= 0)):
                raise DataFormatError(f"Invalid time/LWsky data in {nc_path}")
            return {"time": times, "LWsky": sky}

        path = self.path / f"timedeplw.inp.{self.expnr}"
        data = np.loadtxt(path, skiprows=2, ndmin=2)
        if data.shape[1] != 2 or not np.isfinite(data).all() or np.any(np.diff(data[:, 0]) <= 0):
            raise DataFormatError(f"Invalid time/LWsky columns in {path}")
        return {"time": data[:, 0], "LWsky": data[:, 1]}

    def load_seb(self) -> Dict[str, np.ndarray]:
        """
        Load all surface energy balance terms.
        
        Returns
        -------
        dict
            Dictionary containing all SEB terms:
            - Kstar: Net shortwave radiation
            - Lstar: Net longwave radiation
            - Lin: Incoming longwave
            - Lout: Outgoing longwave
            - H: Sensible heat flux
            - E: Latent heat flux
            - G: Ground heat flux
            - Tsurf: Surface temperature
            - t: Time array
        
        Examples
        --------
        >>> seb = sim.load_seb()
        >>> print(seb['Kstar'].shape)
        >>> seb_avg = sim.area_average_seb(seb)
        """
        # Read every energy-balance term in a single open of facEB (previously
        # this file was opened once per term); likewise facT in a single open.
        try:
            eb = self._load_nc_vars(
                self.path / f"facEB.{self.expnr}.nc",
                ['t', 'netsw', 'LWin', 'LWout', 'hf', 'ef'],
            )
        except FileNotFoundError:
            raise FileNotFoundError(
                f"Surface energy balance file facEB.{self.expnr}.nc not found in {self.path}"
            )
        t = eb['t']
        K = eb['netsw']
        Lin = eb['LWin']
        Lout = eb['LWout']
        H = eb['hf']
        E = eb['ef']

        # Load temperature data for ground heat flux calculation (one open).
        temp = self._load_nc_vars(self.path / f"facT.{self.expnr}.nc", ['T', 'dTdz'])
        T = temp['T']
        dTdz = temp['dTdz']
        lam = self.assign_prop_to_fac('lam')

        # Calculate derived quantities
        L = Lin - Lout
        # Data now comes as (fct, lyr, time) from _load_ncdata, transposed to match MATLAB
        # lam is (n_facets, n_layers), dTdz is (n_facets, n_layers, n_time)
        G = -lam[:, 0, np.newaxis] * dTdz[:, 0, :]  # Ground heat flux: (n_facets, n_time)
        Tsurf = T[:, 0, :]  # Surface temperature: (n_facets, n_time)
        
        # All data is already in MATLAB convention: (n_facets, n_time)
        # _load_ncdata transposes from NetCDF (time, fct) to (fct, time)
        return {
            'Kstar': K,
            'Lstar': L,
            'Lin': Lin,
            'Lout': Lout,
            'H': -H,  # Sign convention
            'E': -E,  # Sign convention
            'G': G,
            'Tsurf': Tsurf,
            't': t
        }
    
    # ===== Facet Analysis Methods =====
    
    def assign_prop_to_fac(self, prop: str) -> np.ndarray:
        """
        Assign facet type property to individual facets.
        
        Parameters
        ----------
        prop : str
            Property name from factypes (e.g., 'al', 'em', 'z0', 'lam')
        
        Returns
        -------
        ndarray
            Property values for each facet
        
        Examples
        --------
        >>> albedo = sim.assign_prop_to_fac('al')
        >>> emissivity = sim.assign_prop_to_fac('em')
        """
        if not self._lffactypes or not self._lffacets:
            # Preprocessing may have generated facet metadata after UDBase was
            # initialized. Only fall back to re-reading from disk when the
            # required data is currently missing in memory.
            self._load_facet_data()

        if not self._lffactypes:
            raise ValueError(f"factypes.inp.{self.expnr} required for this method")
        
        if not self._lffacets:
            raise ValueError(f"facets.inp.{self.expnr} required for this method")
        
        if prop not in self.factypes:
            raise KeyError(f"Property '{prop}' not found in factypes")
        
        # Get property values and type IDs. ``np.asarray`` so a non-array
        # property such as ``factypes['name']`` (a Python list of strings) also
        # has ``.ndim``/``.shape`` and does not crash with an AttributeError.
        prop_vals = np.asarray(self.factypes[prop])
        type_ids = self.factypes['id']
        facet_types = self.facs['typeid']

        # Warn (rather than silently return NaN) when some facets reference a
        # walltype id that is absent from factypes: those entries stay unfilled.
        unmatched = ~np.isin(facet_types, type_ids)
        n_unmatched = int(np.count_nonzero(unmatched))
        if n_unmatched:
            missing = np.unique(facet_types[unmatched])
            warnings.warn(
                f"assign_prop_to_fac('{prop}'): {n_unmatched} facet(s) reference "
                f"typeid(s) {missing.tolist()} not present in factypes; their "
                f"values are left unassigned."
            )

        # Map type IDs to property values. Non-numeric properties (e.g. names)
        # use an object fill so string values survive; numeric ones use NaN.
        if np.issubdtype(prop_vals.dtype, np.number):
            fill, out_dtype = np.nan, float
        else:
            fill, out_dtype = None, object

        if prop_vals.ndim == 1:
            # 1D property (e.g., albedo, or name strings)
            result = np.full(len(facet_types), fill, dtype=out_dtype)
            for i, tid in enumerate(type_ids):
                result[facet_types == tid] = prop_vals[i]
        else:
            # 2D property (e.g., layer thicknesses)
            result = np.full((len(facet_types), prop_vals.shape[1]), fill, dtype=out_dtype)
            for i, tid in enumerate(type_ids):
                result[facet_types == tid, :] = prop_vals[i, :]

        return result
    
    def area_average_fac(self, var: np.ndarray, sel: Optional[np.ndarray] = None) -> np.ndarray:
        """
        Area-weighted average of facet data.
        
        Parameters
        ----------
        var : ndarray
            Facet variable to average. Can be:
            - 1D array with shape (n_facets,)
            - 2D array with shape (n_facets, n_times) or (n_times, n_facets)
            Method auto-detects which dimension is facets based on size.
        sel : ndarray, optional
            Boolean mask or indices to select subset of facets
        
        Returns
        -------
        ndarray
            Area-averaged values. Same shape as input except facet dimension is removed.
        
        Examples
        --------
        >>> H_avg = sim.area_average_fac(H)
        >>> # Average over specific facets
        >>> roof_facets = sim.facs['typeid'] == 1
        >>> H_avg_roof = sim.area_average_fac(H, roof_facets)
        """
        if not self._lffacetarea:
            raise ValueError(f"facetarea.inp.{self.expnr} required for this method")
        
        areas = self.facs['area']
        n_facets = len(areas)
        
        if sel is None:
            sel = slice(None)
            sel_areas = areas
        else:
            sel_areas = areas[sel]
        
        # Handle different array dimensions
        if var.ndim == 1:
            # Simple 1D case
            total_var = np.sum(var[sel] * sel_areas)
            total_area = np.sum(sel_areas)
            return total_var / total_area
        elif var.ndim == 2:
            # Determine which axis is facets. When BOTH axes equal n_facets the
            # auto-detection is ambiguous; warn and fall through to the axis-0
            # (facets-first) interpretation so the choice is at least visible.
            if var.shape[0] == n_facets and var.shape[1] == n_facets:
                warnings.warn(
                    f"area_average_fac: var shape {var.shape} is square and both "
                    f"axes match n_facets={n_facets}; assuming facets are axis 0. "
                    f"Pass a non-square array or pre-select to disambiguate."
                )
            if var.shape[0] == n_facets:
                # Shape (n_facets, n_other) - facets in first dimension
                if isinstance(sel, slice):
                    total_var = np.sum(var * areas[:, np.newaxis], axis=0)
                else:
                    total_var = np.sum(var[sel, :] * sel_areas[:, np.newaxis], axis=0)
                total_area = np.sum(sel_areas)
                return total_var / total_area
            elif var.shape[1] == n_facets:
                # Shape (n_other, n_facets) - facets in second dimension  
                if isinstance(sel, slice):
                    total_var = np.sum(var * areas[np.newaxis, :], axis=1)
                else:
                    total_var = np.sum(var[:, sel] * sel_areas[np.newaxis, :], axis=1)
                total_area = np.sum(sel_areas)
                return total_var / total_area
            else:
                raise ValueError(f"Neither dimension of var {var.shape} matches number of facets {n_facets}")
        else:
            raise ValueError(f"area_average_fac only supports 1D and 2D arrays, got shape {var.shape}")
    
    def area_average_seb(self, seb: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
        """
        Area-average all surface energy balance terms.
        
        Parameters
        ----------
        seb : dict
            Dictionary from load_seb()
        
        Returns
        -------
        dict
            Area-averaged SEB terms
        
        Examples
        --------
        >>> seb = sim.load_seb()
        >>> seb_avg = sim.area_average_seb(seb)
        >>> import matplotlib.pyplot as plt
        >>> plt.plot(seb_avg['t'], seb_avg['Kstar'])

        Notes
        -----
        Every SEB term present in ``seb`` is area-averaged, including the
        surface temperature ``Tsurf`` returned by :meth:`load_seb` (previously
        dropped despite the "all surface energy balance terms" contract). ``t``
        is passed through unchanged. Terms absent from ``seb`` are skipped, so a
        partial input dict maps to a partial output dict.
        """
        # Area-average every facet-valued term; pass the time axis through.
        out: Dict[str, np.ndarray] = {}
        for key, val in seb.items():
            if key == 't':
                out['t'] = val
            else:
                out[key] = self.area_average_fac(val)
        return out
    
    @staticmethod
    def time_average(var: np.ndarray, other: Optional[np.ndarray] = None):
        """Time-average a variable (thin wrapper over :func:`udstats.time_average`)."""
        return udstats.time_average(var, other)

    @staticmethod
    def merge_stat(X: np.ndarray, *args, Y: Optional[np.ndarray] = None,
                   XpXp: Optional[np.ndarray] = None,
                   XpYp: Optional[np.ndarray] = None):
        """Merge short-window statistics (thin wrapper over :func:`udstats.merge_stat`)."""
        return udstats.merge_stat(X, *args, Y=Y, XpXp=XpXp, XpYp=XpYp)

    @staticmethod
    def coarsegrain_field(var: np.ndarray, Lflt: np.ndarray,
                          xm: np.ndarray, ym: np.ndarray) -> np.ndarray:
        """2-D periodic box filter (thin wrapper over :func:`udstats.coarsegrain_field`)."""
        return udstats.coarsegrain_field(var, Lflt, xm, ym)
    
    def plot_veg(self, veg: Optional[Dict[str, Any]] = None, show: bool = False,
                 backend: Optional[str] = None, **kwargs):
        """Plot vegetation on top of the geometry using the visualization facade.

        ``show`` defaults to ``False`` (returns the figure/plotter without
        displaying it), consistent with the other overlay plots
        (``plot_scalar_source``, ``plot_trees``). Remaining keyword arguments
        (e.g. ``color``, ``opacity``) are forwarded to :meth:`UDVis.plot_veg`.
        """
        return self.vis.plot_veg(veg=veg, show=show, backend=backend, **kwargs)

    def plot_scalar_source(
        self,
        scalar_sources: Optional[Dict[str, Dict[int, np.ndarray]]] = None,
        scalar_index: Optional[int] = None,
        show: bool = False,
        backend: Optional[str] = None,
    ):
        """Plot scalar point and line sources on top of the geometry.

        ``show`` defaults to ``False`` (returns the figure/plotter without
        displaying it), like the other overlay plots.
        """
        return self.vis.plot_scalar_source(
            scalar_sources=scalar_sources,
            scalar_index=scalar_index,
            show=show,
            backend=backend,
        )

    def plot_veg_outline(self, veg: Optional[Dict[str, Any]] = None, show: bool = False,
                         backend: Optional[str] = None, **kwargs):
        """Plot vegetation voxels over outline-style geometry via the facade.

        Same vegetation rendering as :meth:`plot_veg` but on the outline base
        of ``show_outline`` instead of the full wireframe. ``show`` defaults
        to ``False``; remaining keyword arguments (``color``, ``opacity``,
        ``line_width``, ``angle_threshold``) are forwarded to
        :meth:`UDVis.plot_veg_outline`.
        """
        return self.vis.plot_veg_outline(veg=veg, show=show, backend=backend, **kwargs)

    def plot_trees(self, show: bool = False, **kwargs):
        """Backward-compatible alias for :meth:`plot_veg`.

        ``UDVis`` exposes only ``plot_veg`` (vegetation is the current name for
        what legacy cases called "trees"), so forward there rather than to a
        nonexistent ``UDVis.plot_trees``. ``show`` defaults to ``False``;
        remaining keyword arguments (``backend``, ``color``, ``opacity``, ...)
        are forwarded unchanged.
        """
        return self.vis.plot_veg(show=show, **kwargs)
    
    def plot_fac(self, var: np.ndarray, building_ids: Optional[np.ndarray] = None,
                 show: bool = True, backend: Optional[str] = None):
        """Plot facet data as a 3D surface.

        Parameters
        ----------
        show : bool, default True
            Display the plot immediately. Unlike the overlay plots
            (``plot_veg``/``plot_scalar_source``/``plot_trees``, which default
            to ``False``), the standalone facet/building plots default to
            ``True``.
        backend : {"plotly", "pyvista"}, optional
            Rendering backend; defaults to the backend chosen when this UDBase
            was constructed (``UDBase(..., backend=...)``).
        """
        return self.vis.plot_fac(var=var, building_ids=building_ids, show=show, backend=backend)
    
    def plot_fac_type(self, building_ids: Optional[np.ndarray] = None,
                      show_outlines: bool = True, angle_threshold: float = 45.0, show: bool = True,
                      backend: Optional[str] = None):
        """Plot the different surface types in the geometry using the visualization facade.

        ``show`` defaults to ``True`` (displays immediately), like the other
        standalone facet/building plots.
        """
        return self.vis.plot_fac_type(
            building_ids=building_ids,
            show_outlines=show_outlines,
            angle_threshold=angle_threshold,
            show=show,
            backend=backend,
        )
    
    def convert_fac_to_field(self, var: np.ndarray, facsec: Optional[Dict] = None,
                            dz: Optional[np.ndarray] = None) -> np.ndarray:
        """
        Convert a facet variable to a 3D field density.
        
        This method converts facet-based data to a 3D volumetric field by
        distributing facet areas into grid cells. Useful for computing volume
        integrals of surface quantities.
        
        Parameters
        ----------
        var : ndarray, shape (n_facets,)
            Facet variable to convert to field
        facsec : dict, optional
            Facet sections dictionary. If None, uses self.facsec['c']
        dz : ndarray, optional
            Vertical grid spacing. If None, uses self.dzt
            
        Returns
        -------
        fld : ndarray, shape (itot, jtot, ktot)
            3D field density [var_units / m]
            
        Raises
        ------
        ValueError
            If facet section data is not available
            
        Notes
        -----
        The conversion computes a density field where each cell contains:
        fld[i,j,k] = sum(var[facid] * area / (dx * dy * dz))
        
        This is used internally by calculate_frontal_properties() to compute
        frontal area densities from projected facet areas.
        
        Examples
        --------
        Convert surface temperature to a field:
        >>> Ts = sim.load_fac_temperature('Ts')
        >>> T_field = sim.convert_fac_to_field(Ts[:, 0])
        
        Use custom facet sections (e.g., for u-grid):
        >>> var = np.random.randn(sim.geom.n_faces)
        >>> fld = sim.convert_fac_to_field(var, facsec=sim.facsec['u'])
        """
        # Check that facet sections are available
        if not hasattr(self, 'facsec') or self.facsec is None:
            raise ValueError(
                "This method requires facet section data. "
                f"Ensure {self.ffacet_sections}_(u,v,w,c).txt and "
                f"{self.ffluid_boundary}_(u,v,w,c).txt files exist."
            )
        
        # Gather case state and delegate the maths to the pure helper.
        if facsec is None:
            facsec = self.facsec['c']
        if dz is None:
            dz = self.dzt

        return udfacet.facsec_to_field(
            var, facsec, dz, (self.itot, self.jtot, self.ktot), self.dx, self.dy
        )
    
    def convert_facvar_to_field(self, var: np.ndarray, facsec: Dict,
                                building_ids: Optional[np.ndarray] = None) -> np.ndarray:
        """
        Transfer a facet variable onto the grid.
        
        Matches MATLAB implementation: convert_facvar_to_field(obj, var, facsec, building_ids)
        
        Parameters
        ----------
        var : ndarray
            Facet variable (e.g., from load_fac_eb, load_fac_temperature)
        facsec : dict
            Facet section structure (e.g., obj.facsec['u'])
        building_ids : array-like, optional
            Array of building IDs to include. If None, all buildings included.
            
        Returns
        -------
        ndarray
            Variable on the grid (itot x jtot x ktot)
            
        Examples
        --------
        >>> # Convert all facets
        >>> fld = sim.convert_facvar_to_field(var, sim.facsec['c'])
        
        >>> # Convert only specific buildings
        >>> fld = sim.convert_facvar_to_field(var, sim.facsec['c'], [1, 5, 10])
        """
        # Normalize by converting ones, then divide actual values by normalization
        norm = self.convert_facflx_to_field(np.ones_like(var), facsec, self.dzt, building_ids)
        norm[norm == 0] = 1  # Avoid NaNs
        fld = self.convert_facflx_to_field(var, facsec, self.dzt, building_ids) / norm
        return fld
    
    def convert_facflx_to_field(self, var: np.ndarray, facsec: Dict, dz: np.ndarray,
                                building_ids: Optional[np.ndarray] = None) -> np.ndarray:
        """
        Convert a facet flux variable to a density in a 3D field.
        
        Matches MATLAB implementation: convert_facflx_to_field(obj, var, facsec, dz, building_ids)
        
        Parameters
        ----------
        var : ndarray
            Facet flux variable (e.g., from load_fac_eb)
        facsec : dict
            Facet section structure (e.g., obj.facsec['u'])
        dz : ndarray
            Vertical grid spacing at cell centers (obj.dzt)
        building_ids : array-like, optional
            Array of building IDs to include. If None, all buildings included.
            
        Returns
        -------
        ndarray
            3D field density (itot x jtot x ktot)
            
        Raises
        ------
        ValueError
            If facet section data is not loaded
            
        Examples
        --------
        >>> # Convert all facets
        >>> fld = sim.convert_facflx_to_field(var, sim.facsec['c'], sim.dzt)
        
        >>> # Convert only specific buildings
        >>> fld = sim.convert_facflx_to_field(var, sim.facsec['c'], sim.dzt, [1, 5, 10])
        """
        if not hasattr(self, 'facsec') or self.facsec is None:
            raise ValueError("This method requires facet section data. "
                           "Ensure facet_sections_*.txt and fluid_boundary_*.txt files exist.")
        
        # Optional building-id filtering -> per-facet inclusion mask.
        include_mask = None
        if building_ids is not None:
            face_to_building = self.geom.get_face_to_building_map()
            include_mask = np.isin(face_to_building, np.asarray(building_ids))

        # Delegate to the shared, vectorised scatter (udfacet.facsec_to_field);
        # this used to be a per-section Python loop duplicated from that helper.
        return udfacet.facsec_to_field(
            var,
            facsec,
            dz,
            (self.itot, self.jtot, self.ktot),
            self.dx,
            self.dy,
            include_mask=include_mask,
        )
    
    def load_facsec(self, var: str) -> Dict[str, np.ndarray]:
        """
        Load facet section information for a specific variable.
        
        Matches MATLAB implementation: load_facsec(obj, strvar)
        
        Parameters
        ----------
        var : str
            Variable name ('u', 'v', 'w', or 'c')
            
        Returns
        -------
        dict
            Dictionary with keys:
            - 'facid': Facet IDs (0-based)
            - 'area': Facet section areas
            - 'locs': Fluid boundary point locations (i, j, k), 0-based
            - 'distance': Distances from facet to fluid point
            
        Raises
        ------
        FileNotFoundError
            If facet section or fluid boundary files don't exist
            
        Examples
        --------
        >>> facsec_u = sim.load_facsec('u')
        >>> print(facsec_u.keys())
        """
        # Validate the grid designator up front (like load_slice validates its
        # plane), so an invalid name fails clearly instead of raising an obscure
        # FileNotFoundError for a path that could never exist.
        if var not in ('u', 'v', 'w', 'c'):
            raise ValueError("var must be 'u', 'v', 'w', or 'c'")

        # Load facet section data and fluid boundary points
        if self._inputs.sections(var) is None:
            for name, label in ((self.ffacet_sections, "Facet section"),
                                (self.ffluid_boundary, "Fluid boundary")):
                fname = self.path / f"{name}_{var}.txt"
                if not fname.exists():
                    raise FileNotFoundError(
                        f"{label} file not found: {fname} (nor /ibm/{var} in "
                        f"udales.nc.inp.{self.expnr})")
        facsecs, fluid_boundary = self._facsec_arrays(var)

        # Create structure matching MATLAB
        data = {
            'facid': facsecs[:, 0].astype(int) - 1,
            'area': facsecs[:, 1],
            'locs': fluid_boundary[facsecs[:, 2].astype(int) - 1, :].astype(int),
            'distance': facsecs[:, 3]
        }
        
        return data
    
    def calculate_frontal_properties(self) -> Dict[str, Any]:
        """
        Calculate skyline, frontal areas, and blockage ratios.
        
        Computes geometric properties of the urban canopy including:
        - Skyline profiles in x and y directions
        - Total frontal areas perpendicular to x and y
        - Blockage ratios (fraction of frontal area blocked)
        
        Returns
        -------
        res : dict
            Dictionary containing:
            - 'skylinex' : ndarray, shape (jtot, ktot)
                Binary indicator of blocked cells in x-direction (y-z plane)
            - 'skyliney' : ndarray, shape (itot, ktot)
                Binary indicator of blocked cells in y-direction (x-z plane)
            - 'Afx' : float
                Total frontal area perpendicular to x-direction [m²]
            - 'Afy' : float
                Total frontal area perpendicular to y-direction [m²]
            - 'brx' : float
                Blockage ratio in x-direction (dimensionless, 0-1)
            - 'bry' : float
                Blockage ratio in y-direction (dimensionless, 0-1)
                
        Raises
        ------
        ValueError
            If geometry or facet section data is not available
            
        Notes
        -----
        The frontal area is the projected area of all surfaces onto a plane
        perpendicular to the flow direction. The blockage ratio is the fraction
        of the domain cross-section that is blocked by buildings.
        
        These quantities are important for understanding drag and flow resistance
        in urban canopies.
        
        Examples
        --------
        >>> props = sim.calculate_frontal_properties()
        >>> print(f"Frontal area (x): {props['Afx']:.1f} m²")
        >>> print(f"Blockage ratio (x): {props['brx']:.3f}")
        >>> 
        >>> # Visualize skyline
        >>> import matplotlib.pyplot as plt
        >>> plt.imshow(props['skylinex'].T, origin='lower', aspect='auto')
        >>> plt.xlabel('j (grid points)')
        >>> plt.ylabel('k (grid points)')
        >>> plt.title('Skyline in x-direction')
        >>> plt.colorbar(label='Blocked (1) / Open (0)')
        >>> plt.show()
        """
        # Check required data
        if self.geom is None:
            raise ValueError("This method requires a geometry (STL) file. "
                           "Ensure stl_file is specified in namoptions.")
        
        if not hasattr(self, 'facsec') or self.facsec is None:
            raise ValueError(
                "This method requires facet section data. "
                f"Ensure {self.ffacet_sections}_(u,v,w,c).txt and "
                f"{self.ffluid_boundary}_(u,v,w,c).txt files exist."
            )
        
        # Get face normals
        norms = self.geom.face_normals
        
        # Create surface quantity for projected area in x and y directions
        # Project onto planes perpendicular to x and y axes
        # Only count outward-facing (negative dot product with axis)
        phix = -np.minimum(np.dot(norms, np.array([1, 0, 0])), 0)
        phiy = -np.minimum(np.dot(norms, np.array([0, 1, 0])), 0)
        
        # Convert to density fields using convert_facflx_to_field (matches MATLAB)
        rhoLx = self.convert_facflx_to_field(phix, self.facsec['c'], self.dzt)
        rhoLy = self.convert_facflx_to_field(phiy, self.facsec['c'], self.dzt)
        
        # Calculate indicator functions for blockage
        # Ibx[j,k] = 1 if any cell along x-direction at (j,k) is blocked
        Ibx = (np.sum(rhoLx, axis=0) > 0).astype(float)
        # Iby[i,k] = 1 if any cell along y-direction at (i,k) is blocked
        Iby = (np.sum(rhoLy, axis=1) > 0).astype(float)
        
        # Integrate to get frontal areas and blockage ratios
        Afx = 0.0
        Afy = 0.0
        brx = 0.0
        bry = 0.0
        
        for k in range(self.ktot):
            # Frontal areas (integrate density over volume)
            Afx += np.sum(rhoLx[:, :, k]) * self.dx * self.dy * self.dzt[k]
            Afy += np.sum(rhoLy[:, :, k]) * self.dx * self.dy * self.dzt[k]
            
            # Blockage ratios (integrate indicator over cross-section)
            brx += np.sum(Ibx[:, k]) * self.dy * self.dzt[k]
            bry += np.sum(Iby[:, k]) * self.dx * self.dzt[k]
        
        # Normalize blockage ratios by total cross-sectional area
        brx /= (self.ylen * self.zsize)
        bry /= (self.xlen * self.zsize)

        # Frontal areas and blockage ratios are returned below; callers that want
        # to display them can format the returned dict (no stdout side effects).
        return {
            'skylinex': Ibx,
            'skyliney': Iby,
            'Afx': Afx,
            'Afy': Afy,
            'brx': brx,
            'bry': bry
        }
    
    def plot_building_ids(self, show: bool = True):
        """Plot building IDs from above (x,y view) with distinct colors.

        ``show`` defaults to ``True`` (displays immediately).
        """
        return self.vis.plot_building_ids(show=show)
    
    def plot_2dmap(self, val: Union[float, np.ndarray], 
                   labels: Optional[Union[str, list]] = None,
                   show: bool = True):
        """Plot a 2D map of buildings colored by a value per building.

        ``show`` defaults to ``True`` (displays immediately).
        """
        return self.vis.plot_2dmap(val=val, labels=labels, show=show)
    
    def __str__(self):
        """User-friendly string representation."""
        return self.__repr__()


from udbase_inputs.convert import ConvertRefused  # noqa: F401  (raised by convert_legacy_inputs)


def convert_legacy_inputs(case_dir, expnr=None, kinds=None, force=False,
                          remove_text=False) -> List[Path]:
    """Convert a case's legacy text inputs into the NetCDF-4 input files.

    Writes up to seven files next to ``namoptions.NNN``: ``udales.nc.inp.NNN`` (prof,
    scalar, IBM), ``udales_forcing.nc.inp.NNN`` (lscale, timedepsurf, timedepnudge),
    ``veg.nc.inp.NNN`` (veg, veg_params), ``veg_forcing.nc.inp.NNN`` (sveg),
    ``geometry.nc.inp.NNN`` (facets, facetarea, svf, vfsparse / vf.nc.inp),
    ``seb.nc.inp.NNN`` (factypes, Tfacinit / Tfacinit_layers), and
    ``seb_forcing.nc.inp.NNN`` (netsw / timedepsw, timedeplw).  ``kinds`` restricts the
    conversion to a subset of those seven file kinds.  Each file is verified bit-exactly
    and returned.  Only ``timedepsveg.inp.NNN`` stays text (never converted and never
    removed).  A group already in an existing file raises ``FileExistsError`` unless
    ``force=True`` (rewrite the whole file); a stale signature raises ``ValueError``.
    ``remove_text=True`` deletes the converted legacy files after the verified write.
    namoptions is never edited.
    """
    from udbase_inputs.convert import convert_case
    return convert_case(case_dir, expnr=expnr, kinds=kinds, force=force, verify=True,
                        remove_text=remove_text)


def write_input_groups(case_dir, kind, groups, expnr=None, cfg=None) -> Path:
    """Merge ``groups`` into the ``kind`` NetCDF input file of the case; return its path.

    Only the given groups (``{group path: {variable: array}}``, validated against
    ``udbase_inputs.schema``) are replaced; the file's other groups stay, and the file is
    replaced atomically.  The signature attributes come from the case's namoptions; a
    forcing kind (``udales_forcing``, ``veg_forcing``, ``seb_forcing``) also records the
    ``signature_id`` of the component file it drives and raises ``ValueError`` when that
    file is missing (except ``seb_forcing`` with ``/lw`` only when ``seb.nc.inp`` is absent).
    An existing file whose signature differs raises ``ValueError``: delete it or rerun the
    preprocessing.  ``cfg`` (a ``udbase_inputs.legacy.CaseConfig``) replaces the values read
    from namoptions, for a run whose parameters were set in Python.
    """
    from udbase_inputs.writer import write_groups
    return write_groups(case_dir, kind, groups, expnr=expnr, cfg=cfg)


if __name__ == "__main__":
    # Basic test
    print("UDBase module loaded successfully")
    print("\nUsage:")
    print("  from udbase import UDBase")
    print("  sim = UDBase(expnr=65, path='experiments/065')")
