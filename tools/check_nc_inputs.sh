#!/usr/bin/env bash
# uDALES (https://github.com/uDALES/u-dales).
# GNU General Public License v3 or later, see <http://www.gnu.org/licenses/>.
#
# Sourced by the *_execute.sh scripts. Defines check_nc_inputs <case dir> <expnr>:
# the solver reads its non-facet inputs from NetCDF-4 files (udales.nc.inp.NNN,
# udales_forcing.nc.inp.NNN, veg.nc.inp.NNN, veg_forcing.nc.inp.NNN). If a case
# still has the text files that one of them replaces but not that NetCDF file,
# print how to convert and return 1. Shell only, no Python needed.
# Keep the lists in step with legacy_names in src/in_readncinputs.f90.

check_nc_inputs() {
    local dir="$1" exp="$2" bad=0
    local stem names f x
    for stem in udales udales_forcing veg veg_forcing; do
        names=()
        case "$stem" in
            udales)
                for f in "prof.inp.$exp" "scalar.inp.$exp"; do
                    [ -e "$dir/$f" ] && names+=("$f")
                done
                for x in u v w c; do
                    for f in "solid_$x.txt" "fluid_boundary_$x.txt" "facet_sections_$x.txt"; do
                        [ -e "$dir/$f" ] && names+=("$f")
                    done
                done ;;
            udales_forcing)
                for f in "lscale.inp.$exp" "timedepsurf.inp.$exp" "timedepnudge.inp.$exp"; do
                    [ -e "$dir/$f" ] && names+=("$f")
                done ;;
            veg)
                for f in "veg.inp.$exp" "veg_params.inp.$exp"; do
                    [ -e "$dir/$f" ] && names+=("$f")
                done ;;
            veg_forcing)
                for f in "sveg.inp.$exp"; do
                    [ -e "$dir/$f" ] && names+=("$f")
                done ;;
        esac
        if [ ${#names[@]} -gt 0 ] && [ ! -e "$dir/$stem.nc.inp.$exp" ]; then
            local joined
            joined=$(printf '%s, ' "${names[@]}"); joined=${joined%, }
            echo "ERROR: $exp has text inputs ($joined) but no $stem.nc.inp.$exp. Convert them with: bin/ud_inp2nc $dir" >&2
            bad=1
        fi
    done
    return $bad
}
