#!/bin/sh
# Checks that files written by bellhopcxx can be read back in without changing anything:
# - environment files written by bhc::writeenv() give the same results as the originals
# - results loaded by bhc::readout() are the same when written out again
# Run from the repo root, after building.
# usage: ./test_roundtrip.sh [dim:name ...]    e.g. ./test_roundtrip.sh 2D:MunkB_OneBeam
# The results must be identical. For some other inputs, e.g. 3D:KR3d_ray, they are not,
# because the rounding of the coordinates (km <-> m) moves rays which are exactly on the
# boundary between two bathymetry segments.

if [ $# -eq 0 ]; then
    # Single beam; quad SSP; hexahedral SSP whose grid extends below the bottom;
    # hexahedral SSP with reflections from an acousto-elastic bottom (uses the density)
    set -- 2D:MunkB_OneBeam 2D:MunkB_ray_rot 3D:MunkRot3D_onebeam Nx2D:TaiwanNx2D_ray
fi

bin=$(pwd)/bin
in=$(pwd)/test/in
tmp=$(mktemp -d) || exit 1
trap 'rm -rf "${tmp:?}"' EXIT
failed=0

fail() {
    echo "FAIL $1: $2"
    cat "$tmp/log"
    failed=$((failed + 1))
}

# Compare the results of the original run to those with the given file root
compare() {
    compared=0
    for ext in ray shd arr; do
        [ -f "$name.$ext" ] || continue
        compared=1
        cmp "$name.$ext" "$1.$ext" > "$tmp/log" 2>&1 || fail "$t" "$1: different .$ext"
    done
    : > "$tmp/log"
    [ $compared -eq 1 ] || fail "$t" "no output to compare"
}

for t in "$@"; do
    dim=${t%%:*}
    name=${t#*:}
    before=$failed
    dir=$tmp/$dim-$name
    mkdir "$dir"
    cp "$in/$name".* "$dir" || exit 1
    cd "$dir" || exit 1
    if ! "$bin/bellhopcxx" -1 --"$dim" "$name" > "$tmp/log" 2>&1; then
        fail "$t" "could not run the original"
    else
        if ! "$bin/writeenv" --"$dim" "$name" writeenv > "$tmp/log" 2>&1; then
            fail "$t" "writeenv failed"
        elif ! "$bin/bellhopcxx" -1 --"$dim" writeenv > "$tmp/log" 2>&1; then
            fail "$t" "could not run the environment file from writeenv"
        else
            compare writeenv
        fi
        if ! "$bin/readout" --"$dim" "$name" readout > "$tmp/log" 2>&1; then
            fail "$t" "readout failed"
        else
            compare readout
        fi
    fi
    [ $failed -ne "$before" ] || echo "pass $t"
    cd "$tmp" || exit 1
done

[ $failed -eq 0 ] || { echo "$failed failed"; exit 1; }
echo "All $# passed"
