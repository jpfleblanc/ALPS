#!/bin/bash
# Local test builds of opendf with one or both of the corrections undone.
# usage: build_variants.sh ALPS_BUILD OUT     ALPS_BUILD: a Ninja build folder with the targets opendf and opendf_atomic built
# Only ladder_df.cpp is compiled again, from a changed copy; the source tree and the build are not touched.
set -e
B=$(realpath "$1"); mkdir -p "$2"; O=$(realpath "$2"); N=${NINJA:-ninja}
SRC=$(grep -m1 CMAKE_HOME_DIRECTORY "$B/CMakeCache.txt" | cut -d= -f2)/src/apps/dmft/opendf/src/ladder_df.cpp
cd "$B"
CC=$($N -t commands opendf | grep -m1 -- "-c $SRC"); LD=$($N -t commands opendf | grep -- "-o bin/opendf ")
OBJ=$(sed 's/.* -o \([^ ]*\) .*/\1/' <<<"$CC")
for v in ${VARIANTS:-bubble_undone weight_undone both_undone no_subtraction}; do
  D=$O/$v; mkdir -p "$D"; cp "$SRC" "$D/ladder_df.cpp"
  # the original leaves out the last frequency of the grid in the bubble at Omega != 0
  case $v in bubble_undone|both_undone) sed -i 's/w + m >= 0 \&\& w + m < nw()) {/w + m >= 0 \&\& w + m < nw() - 1) {/' "$D/ladder_df.cpp";; esac
  # the original subtracts half of the first and the second order
  case $v in weight_undone|both_undone) sed -i 's/0.5 \* bs.second_order().diagonal()/0.5 * (bs.second_order() + *v).diagonal()/' "$D/ladder_df.cpp";;
  # not the original: the second order counted in both channels
  no_subtraction) sed -i 's/ - 0.5 \* bs.second_order().diagonal()//' "$D/ladder_df.cpp";; esac
  echo "$v: $(diff "$SRC" "$D/ladder_df.cpp" | grep -c '^>') line(s) changed"
  C=${CC//$OBJ/$D/ladder_df.o}; C=${C/-c $SRC/-I$(dirname "$SRC") -c $D/ladder_df.cpp}
  eval "$C"; cp lib/libalps_opendf.a "$D/"; ar d "$D/libalps_opendf.a" ladder_df.cpp.o; ar q "$D/libalps_opendf.a" "$D/ladder_df.o"; ranlib "$D/libalps_opendf.a"
  L=${LD/-o bin\/opendf /-o $D/opendf }; eval "${L/lib\/libalps_opendf.a/$D/libalps_opendf.a}"
  ln -sf "$B/bin/opendf_atomic" "$D/opendf_atomic"
done
