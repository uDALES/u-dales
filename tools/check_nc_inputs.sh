#!/usr/bin/env bash
# uDALES (https://github.com/uDALES/u-dales).
# GNU General Public License v3 or later, see <http://www.gnu.org/licenses/>.
#
# Sourced by the *_execute.sh scripts. Defines check_nc_inputs <case dir> <expnr>:
# the solver reads its non-facet inputs from NetCDF-4 files (udales.nc.inp.NNN,
# udales_forcing.nc.inp.NNN, veg.nc.inp.NNN, veg_forcing.nc.inp.NNN). If a case
# still has the text files that one of them replaces but not that NetCDF file,
# print how to convert and return 1. Shell only, no Python needed.
# The vegetation stems (veg, veg_forcing) are checked only when ltrees is on in the case's
# namoptions.NNN, because the solver opens veg.nc.inp.NNN only under ltrees; leftover
# vegetation text of a case with ltrees off does not block the run.
# Keep the lists in step with legacy_names in src/in_readncinputs.f90.

_check_nc_inputs_bin="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)/bin/ud_inp2nc"

check_nc_inputs() {
    local dir="$1" exp="$2" bad=0
    local stem names f x trees=0
    # ltrees from namoptions.NNN (last uncommented assignment wins; .true./.t./T)
    if [ -f "$dir/namoptions.$exp" ]; then
        if sed -e 's/!.*//' "$dir/namoptions.$exp" | tr 'A-Z' 'a-z' | tr -d ' \t' \
            | grep '^ltrees=' | tail -n 1 | grep -Eq '^ltrees=\.?t'; then
            trees=1
        fi
    fi
    for stem in udales udales_forcing veg veg_forcing; do
        case "$stem" in veg|veg_forcing) [ "$trees" = 1 ] || continue ;; esac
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
            echo "ERROR: case $exp has text inputs ($joined) but no $stem.nc.inp.$exp. Convert them with: \"$_check_nc_inputs_bin\" \"$dir\"" >&2
            bad=1
        fi
    done
    return $bad
}
