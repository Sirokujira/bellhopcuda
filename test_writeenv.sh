#!/bin/sh
# Checks that environment files written by bhc::writeenv() can be read back in, and give
# the same results as the originals. Run from the repo root, after building.
# usage: ./test_writeenv.sh [dim:name ...]    e.g. ./test_writeenv.sh 2D:MunkB_OneBeam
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
    elif ! "$bin/writeenv" --"$dim" "$name" rewritten > "$tmp/log" 2>&1; then
        fail "$t" "writeenv failed"
    elif ! "$bin/bellhopcxx" -1 --"$dim" rewritten > "$tmp/log" 2>&1; then
        fail "$t" "could not run the rewritten environment file"
    else
        compared=0
        for ext in ray shd arr; do
            [ -f "$name.$ext" ] || continue
            compared=1
            cmp "$name.$ext" "rewritten.$ext" > "$tmp/log" 2>&1 \
                || fail "$t" "different .$ext results"
        done
        : > "$tmp/log"
        [ $compared -eq 1 ] || fail "$t" "no output to compare"
    fi
    [ $failed -ne "$before" ] || echo "pass $t"
    cd "$tmp" || exit 1
done

[ $failed -eq 0 ] || { echo "$failed failed"; exit 1; }
echo "All $# passed"
