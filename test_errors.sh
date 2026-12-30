#!/bin/bash
# bellhopcxx / bellhopcuda - C++/CUDA port of BELLHOP underwater acoustics simulator
# Copyright (C) 2021-2023 The Regents of the University of California
# c/o Jules Jaffe team at SIO / UCSD, jjaffe@ucsd.edu
# Based on BELLHOP, which is Copyright (C) 1983-2022 Michael B. Porter
#
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE. See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# this program. If not, see <https://www.gnu.org/licenses/>.

# Check that invalid command lines and input files give an error message, not a
# crash or a wrong result. Exit code 1 is an error message; a crash is 128 or more.

cd "$(dirname "$0")" || exit 1
exe=$(pwd)/bin/bellhopcxx
in=$(pwd)/test/in
tmp=$(mktemp -d) || exit 1
trap 'rm -rf "${tmp:?}"' EXIT
cd "$tmp" || exit 1
failed=0

# expect (exit code) (text which must be in the output) (arguments)
expect() {
    code=$1
    text=$2
    shift 2
    "$exe" -1 "$@" > log 2>&1
    res=$?
    if [ $res -ne "$code" ] || ! grep -q -e "$text" log; then
        echo "FAIL $*: exit code $res, expected $code and \"$text\""
        cat log
        failed=$((failed + 1))
    fi
}

# bad (test) (extension) (line number) (new line) (dimensions) (text)
# Replace one line of an input file
bad() {
    rm -f x.*
    for f in "$in/$1".*; do cp "$f" "x.${f##*.}"; done
    awk -v n="$3" -v new="$4" 'NR == n { print new; next } { print }' \
        "$in/$1.$2" > "x.$2"
    expect 1 "$6" "$5" x
}

cp "$in"/MunkB_OneBeam.env .
expect 0 "" -2 --mem=5000000000 MunkB_OneBeam
expect 1 "invalid" -2 --mem=99999999999999999999 MunkB_OneBeam
expect 1 "invalid" -2 --mem=99999999999G MunkB_OneBeam
expect 1 "1000 bytes is an unreasonably small" -2 --mem=1k MunkB_OneBeam
expect 1 "invalid" -2 --gpu=99999999999 MunkB_OneBeam
expect 1 "Must provide" -2 --writeenv= MunkB_OneBeam
expect 1 "" -2 does_not_exist
expect 0 "" -2 --writeenv=copy MunkB_OneBeam
expect 1 "Unable to open" -2 --writeenv=no_dir/copy MunkB_OneBeam
[ -s copy.env ] || { echo "FAIL --writeenv: no file"; failed=$((failed + 1)); }

bad test_trc trc 1 "-5" -2 "must be at least 2"
bad test_trc trc 1 "0" -2 "must be at least 2"
bad test_pat sbp 1 "-5" -2 "must be at least 2"
bad DickinsB bty 2 "2147483647" -2 "exceeds limit"
bad DickinsB bty 2 "-1" -2 "must be at least 1"
bad MunkB_ray_rot ssp 1 "-2147483648" -2 "must be at least 2"
# In an irregular grid, the receivers are pairs of depths and ranges
bad lower_half_gbt env 13 "499" -2 "Irregular grid option selected with NRz not equal"
bad lower_half_gbt env 16 "10 0.01 /" -2 "Receiver ranges are not monotonically"

# Values which can't be used in the calculation
bad MunkB_OneBeam env 2 "nan" -2 "Frequency = nan is invalid"
bad MunkB_OneBeam env 43 "nan nan /" -2 "RayAnglesElevation = nan is invalid"
bad MunkB_OneBeam env 43 "$(seq 99 -2 1 | sed 's/$/ nan/' | tr '\n' ' ')" -2 "RayAnglesElevation = nan"
bad MunkB_OneBeam env 44 "-100 5500 101" -2 "deltas = -100 is invalid"
bad MunkB_OneBeam env 7 "200 0 /" -2 "Sound speed = 0 is invalid"
bad MunkB_OneBeam env 7 "200 1530.29 0 1 -0.1 /" -2 "alphaI = -0.1 must not be negative"
bad test_trc trc 2 "0 -1 0 90 -1 0" -2 "Reflection coefficient = -1 must not be negative"

# Output files which can't be opened, or can't be written to because the disk is full
for t in ray:R shd:C arr:A arr:a; do
    ext=${t%:*}
    rm -rf x.*
    cp "$in/test_trc.trc" x.trc
    sed -e "s/'CG RR '/'${t#*:}G RR '/" -e "s/^51  /3  /;s/^21  /3  /" "$in/test_trc.env" > x.env
    expect 0 "" -2 --mem=100M x
    [ -s "x.$ext" ] || { echo "FAIL $t: no output"; failed=$((failed + 1)); }
    rm -f "x.$ext"
    mkdir "x.$ext"
    expect 1 "Unable to open x.$ext for writing" -2 --mem=100M x
    rmdir "x.$ext"
    [ -c /dev/full ] || continue
    ln -s /dev/full "x.$ext"
    expect 1 "Failed to write to x.$ext" -2 --mem=100M x
done

if [ $failed -ne 0 ]; then
    echo "$failed failed"
    exit 1
fi
echo "All passed"
