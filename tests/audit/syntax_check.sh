#!/bin/bash
# Compile-only check (-fsyntax-only -Wall -Wextra) of sources that cannot be linked
# without the full environment. Needs ROOT, correctionlib and the RestFrames headers:
#
#   RESTFRAMES_INC=/path/to/RestFrames/inc tests/audit/syntax_check.sh src/NtupleBase.cc ...
#
# Prints the number of errors and warnings per file; exit 1 on any error.
SRC="$(cd "$(dirname "$0")/../.." && pwd)"
ROOTCFG="${ROOTCONFIG:-root-config}"
CXX="${CXX:-c++}"
RF="${RESTFRAMES_INC:-$(restframes-config --prefix 2>/dev/null)/include}"
CL="$(correction config --cflags 2>/dev/null | sed 's/-std=c++[0-9a-z]*//')"
FLAGS="$($ROOTCFG --cflags) -I$SRC/include -I$RF $CL ${EXTRA_CFLAGS} -fsyntax-only -Wall -Wextra"
rc=0
for f in "$@"; do
  log="$(mktemp)"
  $CXX $FLAGS "$SRC/$f" > "$log" 2>&1
  e=$(grep -c " error: " "$log"); w=$(grep -c " warning: " "$log")
  echo "$f: $e errors, $w warnings"
  [ "$e" -ne 0 ] && { grep " error: " "$log" | head -5; rc=1; }
  [ -n "$SHOW" ] && grep -E "$SHOW" "$log" | head -20
done
exit $rc
