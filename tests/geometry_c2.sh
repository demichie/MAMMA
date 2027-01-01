#!/bin/sh
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cd "$d"
awk 'BEGIN {for (i=0;i<=30;i++) print 5+sin(i/3)}' > DataRadius.txt
awk 'BEGIN {for (i=0;i<=30;i++) print 0.4+0.25*cos(i/4)}' > DataEccentricity.txt
gfortran -fcheck=all "$root/src/geometry.f90" "$root/tests/geometry_c2.f90" -o check
./check
