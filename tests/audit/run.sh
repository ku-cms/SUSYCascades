#!/bin/bash
# Audit regression harness. Builds each standalone test with -Wall -Wextra and
# AddressSanitizer + UndefinedBehaviorSanitizer against this checkout and runs it.
# Needs only ROOT (no RestFrames, LHAPDF or CMSSW).
#
#   tests/audit/run.sh              run every test
#   tests/audit/run.sh test_name    run one test
#   ROOTCONFIG=/path/to/root-config CXX=g++ tests/audit/run.sh
H="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$H/../.." && pwd)"
ROOTCFG="${ROOTCONFIG:-root-config}"
CXX="${CXX:-c++}"
FLAGS="$($ROOTCFG --cflags) -I$SRC/include -O1 -g -Wall -Wextra -fsanitize=address,undefined -fno-omit-frame-pointer"
LIBS="$($ROOTCFG --libs) -Wl,-rpath,$($ROOTCFG --libdir)"
OUT="$(mktemp -d)"
rc=0

# sources_for <test>: the repository sources each test links against
sources_for(){
  sed -n 's|^// *SOURCES: *||p' "$H/$1.cc"
}
needs_for(){
  sed -n 's|^// *NEEDS: *||p' "$H/$1.cc"
}

for t in "$H"/test_*.cc; do
  name="$(basename "$t" .cc)"
  [ -n "$1" ] && [ "$1" != "$name" ] && continue
  srcs=""
  for s in $(sources_for "$name"); do srcs="$srcs $SRC/$s"; done
  extra_flags=""
  for need in $(needs_for "$name"); do
    if [ "$need" = "correctionlib" ]; then
      if command -v correction >/dev/null 2>&1; then
        extra_flags="$extra_flags $(correction config --cflags --ldflags --rpath)"
      else
        echo "[$name] SKIP (correctionlib not found)"
        continue 2
      fi
    fi
  done
  if ! $CXX $FLAGS "$t" $srcs $LIBS $extra_flags -o "$OUT/$name" 2> "$OUT/$name.build.log"; then
    echo "[$name] BUILD FAILED"; tail -5 "$OUT/$name.build.log"; rc=1; continue
  fi
  "$OUT/$name" > "$OUT/$name.run.log" 2>&1; st=$?
  grep -E "^(FAIL|test_)|ERROR: (Address|Leak)Sanitizer|runtime error" "$OUT/$name.run.log" | cut -c1-200 | head -20
  if [ $st -ne 0 ]; then echo "[$name] exit status $st"; rc=1; fi
done
exit $rc
