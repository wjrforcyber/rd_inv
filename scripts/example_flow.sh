#!/bin/bash
# End-to-end example: create choices with full ABC, redistribute with the
# standalone tool, verify with full ABC.
#
# The ABC binary and the benchmark can be defined by the user, in order of
# precedence: command-line flags, then environment variables, then defaults.
#
#   ./scripts/example_flow.sh                          # defaults
#   ./scripts/example_flow.sh -a /path/to/abc          # custom ABC binary
#   ./scripts/example_flow.sh -b /path/to/bench.aig    # custom benchmark
#   ./scripts/example_flow.sh -a abc -b hyp.aig        # both
#   ABC=../../abc/abc BENCH=hyp.aig ./scripts/example_flow.sh   # env form
#
#   -a, --abc <path>     ABC binary built from the fork branch rd_inv_qio
#   -b, --bench <path>   input benchmark (.aig; latches are not supported)
#   -O, --optimal        run the tool's optimal local subset policy (-O)
#   -h, --help           print this help
set -u

ROOT=$(cd "$(dirname "$0")/.." && pwd)
ABC=${ABC:-$(cd "$ROOT/.." && pwd)/abc/abc}
BENCH=${BENCH:-$ROOT/test/bench/adder_norm.aig}

usage() {
    sed -n '3,15p' "$0" | sed 's/^# \{0,1\}//'
    exit ${1:-0}
}

TOOL_FLAGS=""
while [ $# -gt 0 ]; do
    case "$1" in
    -a|--abc)    [ $# -ge 2 ] || usage 1; ABC=$2;   shift 2 ;;
    -b|--bench)  [ $# -ge 2 ] || usage 1; BENCH=$2; shift 2 ;;
    -O|--optimal) TOOL_FLAGS="$TOOL_FLAGS -O"; shift ;;
    -h|--help)   usage 0 ;;
    *)           printf 'unknown argument: %s\n' "$1" >&2; usage 1 ;;
    esac
done

[ -x "$ABC" ] || { printf 'ABC binary not found or not executable: %s\n' \
    "pass -a <path> or set ABC=<path>" >&2; exit 1; }
[ -r "$BENCH" ] || { printf 'benchmark not found or unreadable: %s\n' \
    "pass -b <path> or set BENCH=<path>" >&2; exit 1; }

TMP=${TMPDIR:-/tmp}/rdinv_flow.$$
mkdir -p "$TMP"

say() { printf '\n== %s\n' "$*"; }

say "ABC: $ABC"
say "benchmark: $BENCH"

say "1. full ABC: normalize + create structural choices (&dch)"
"$ABC" -c "read_aiger $BENCH; st; &get; &if -g; &dch; &put; write_aiger $TMP/with_choices.aig; ps" 2>/dev/null | tail -1

say "2. standalone rd_inv: redistribute inverters (choices preserved)$TOOL_FLAGS"
"$ROOT/rd_inv" $TOOL_FLAGS $TMP/with_choices.aig $TMP/redistributed.aig

say "3. full ABC: verify equivalence + choice soundness"
"$ABC" -q "cec -n $TMP/with_choices.aig $TMP/redistributed.aig" 2>&1 | tail -1
"$ABC" -q "read_aiger $TMP/redistributed.aig; cec -c" 2>&1 | grep -E "Verified|Choices"
"$ABC" -q "read_aiger $TMP/redistributed.aig; ps" 2>/dev/null | tail -1

rm -rf "$TMP"
