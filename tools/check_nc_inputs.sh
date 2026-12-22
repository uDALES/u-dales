#!/usr/bin/env bash
# uDALES (https://github.com/uDALES/u-dales).
# GNU General Public License v3 or later, see <http://www.gnu.org/licenses/>.
#
# Sourced by the *_execute.sh scripts. Defines check_nc_inputs <case dir> <expnr>:
# the solver reads its inputs from seven NetCDF-4 files (udales.nc.inp.NNN,
# udales_forcing.nc.inp.NNN, veg.nc.inp.NNN, veg_forcing.nc.inp.NNN,
# geometry.nc.inp.NNN, seb.nc.inp.NNN, seb_forcing.nc.inp.NNN). If a case still
# has the legacy text/vf.nc files that one of them replaces but not that NetCDF
# file, print how to convert and return 1. Shell only, no Python needed.
# The vegetation stems (veg, veg_forcing) are checked only when ltrees is on;
# geometry and seb when libm is on (Fortran default .true.); seb_forcing when
# lEB, ltimedepsw, or ltimedeplw is on.
# Keep the lists in step with legacy_names in src/in_readncinputs.f90.

_check_nc_inputs_bin="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." 2>/dev/null && pwd)/bin/ud_inp2nc"

# Parse a Fortran logical namelist key (last uncommented assignment wins).
# Prints 1 if true, 0 if false, or the default ($3) if absent.
_check_nc_flag() {
    local file="$1" key="$2" def="$3" val=""
    if [ ! -f "$file" ]; then
        echo "$def"
        return
    fi
    val=$(sed -e 's/!.*//' "$file" | tr 'A-Z' 'a-z' | sed -E 's/&[a-z0-9_]+//g' \
          | tr -d ' \t' | tr ',' '\n' | grep "^${key}=" | tail -n 1 || true)
    if [ -z "$val" ]; then
        echo "$def"
    elif printf '%s\n' "$val" | grep -Eq "^${key}=\.?t"; then
        echo 1
    else
        echo 0
    fi
}

check_nc_inputs() {
    local dir="$1" exp="$2" bad=0
    local nam="$dir/namoptions.$exp"
    local stem names f x trees ibm eb tdsw tdlw seb_forcing_on=0
    trees=$(_check_nc_flag "$nam" ltrees 0)
    ibm=$(_check_nc_flag "$nam" libm 1)
    eb=$(_check_nc_flag "$nam" leb 0)
    tdsw=$(_check_nc_flag "$nam" ltimedepsw 0)
    tdlw=$(_check_nc_flag "$nam" ltimedeplw 0)
    if [ "$eb" = 1 ] || [ "$tdsw" = 1 ] || [ "$tdlw" = 1 ]; then
        seb_forcing_on=1
    fi
    for stem in udales udales_forcing veg veg_forcing geometry seb seb_forcing; do
        case "$stem" in
            veg|veg_forcing) [ "$trees" = 1 ] || continue ;;
            geometry|seb)    [ "$ibm" = 1 ] || continue ;;
            seb_forcing)     [ "$seb_forcing_on" = 1 ] || continue ;;
        esac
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
            geometry)
                for f in "facets.inp.$exp" "facetarea.inp.$exp" "svf.inp.$exp" "vfsparse.inp.$exp" "vf.nc.inp.$exp"; do
                    [ -e "$dir/$f" ] && names+=("$f")
                done ;;
            seb)
                for f in "factypes.inp.$exp" "Tfacinit.inp.$exp" "Tfacinit_layers.inp.$exp"; do
                    [ -e "$dir/$f" ] && names+=("$f")
                done ;;
            seb_forcing)
                for f in "netsw.inp.$exp" "timedepsw.inp.$exp" "timedeplw.inp.$exp"; do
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
