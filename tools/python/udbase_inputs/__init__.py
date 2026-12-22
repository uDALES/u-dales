"""Private helper package of :mod:`udbase` for the solver input files.

Holds the NetCDF input format (schema, reader/writer, signature) and the
readers for the legacy text inputs. Only :mod:`udbase` and the tests import
it; other tools (udprep, bin/ud_inp2nc) use the entry points on udbase.
"""
