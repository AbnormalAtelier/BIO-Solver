# Shared helpers for the test scripts; sourced by tests/run_all.sh and tests/<group>/run.sh, not run directly.
# Sourcing it parses the options, moves to the repository root and builds ./fvm (unless --no-build):
#   --no-build  use the existing ./fvm
#   --long      also run the slow checks (the flat plate against Blasius)
# Paths given to the helpers are relative to tests/ (for example diffusion/poisson).
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

build=1 long=0
for arg in "$@"; do
    case "$arg" in
        --no-build) build=0 ;;
        --long) long=1 ;;
        *) echo "usage: $0 [--no-build] [--long]"; exit 2 ;;
    esac
done
(( build == 0 )) || ./build.sh > /dev/null 2>&1 || { echo "build failed (run ./build.sh)"; exit 1; }

fail=0
QUADS=tests/meshes/quads.msh

# <case dir>  <check model>  <tolerance>  [extra check.py args]; the model comes from tests/<group>/check.py
run_case() {
    local name=$1 model=$2 tol=$3; shift 3
    local log; log=$(mktemp)
    if ! ./fvm "tests/$name/case.txt" > "$log" 2>&1; then
        echo "FAIL $name: solver exited with an error"; sed 's/^/    /' "$log"; fail=1
    elif grep -q "^warning" "$log"; then
        echo "FAIL $name: solver warning"; grep "^warning" "$log" | sed 's/^/    /'; fail=1
    else
        printf '%-38s ' "$name"
        python3 "tests/${name%%/*}/check.py" "$model" "tests/$name/result.vtk" --tol "$tol" "$@" || fail=1
    fi
    rm -f "$log"
}

# A case file (given as text, run next to a copy of quads.msh) that must be rejected with a non-zero exit status
# and must not write a result. <label> <case-file text>
expect_error() {
    local label=$1 text=$2 dir; dir=$(mktemp -d)
    cp "$QUADS" "$dir/"
    printf '%s\n' "$text" > "$dir/case.txt"
    if ./fvm "$dir/case.txt" > /dev/null 2>&1; then echo "FAIL $label: expected an error"; fail=1
    elif [[ -e "$dir/result.vtk" ]]; then echo "FAIL $label: wrote a result despite the error"; fail=1
    else printf '%-22s PASS rejected as expected\n' "$label"; fi
    rm -rf "$dir"
}

# Run tests/<name> with one line of its case file replaced, and require a warning matching <pattern>.
# <label> <case dir> <sed expression> <pattern>
expect_warning() {
    local label=$1 name=$2 edit=$3 pattern=$4 dir; dir=$(mktemp -d)
    cp "tests/$name/"*.msh "$dir/" 2> /dev/null
    sed "$edit" "tests/$name/case.txt" > "$dir/case.txt"
    local log; log=$(./fvm "$dir/case.txt" 2>&1)
    if grep -q "warning: .*$pattern" <<< "$log"; then printf '%-22s PASS warned as expected\n' "$label"
    else echo "FAIL $label: expected a warning matching '$pattern'"; fail=1; fi
    rm -rf "$dir"
}

# Run tests/<name> (on a copy of quads.msh) with sed edits applied, and require the same answer as its
# result.vtk from run_case. <label> <case dir> <tolerance> <sed args...>
same_as_case() {
    local label=$1 name=$2 tol=$3; shift 3
    local dir; dir=$(mktemp -d)
    cp "$QUADS" "$dir/"
    sed -e 's|^mesh .*|mesh quads.msh|' "$@" "tests/$name/case.txt" > "$dir/case.txt"
    printf '%-38s ' "$label"
    if ! ./fvm "$dir/case.txt" > /dev/null 2>&1; then echo "FAIL solver error"; fail=1
    else python3 "tests/${name%%/*}/check.py" same "$dir/result.vtk" --ref "tests/$name/result.vtk" --tol "$tol" || fail=1; fi
    rm -rf "$dir"
}

# Order of accuracy: solve on two meshes (h and h/2) and require error(h)/error(h/2) in [lo, hi].
# <label> <case dir> <geo file> <geo variable> <coarse value> <fine value> <lo> <hi> <check model> [check args]
order_test() {
    local label=$1 name=$2 geo=$3 var=$4 coarse=$5 fine=$6 lo=$7 hi=$8 model=$9; shift 9
    if ! command -v gmsh > /dev/null; then printf '%-18s SKIP (gmsh not found)\n' "$label"; return; fi
    local dir errs=() val; dir=$(mktemp -d)
    for val in "$coarse" "$fine"; do
        sed "s/^$var = [^;]*;/$var = $val;/" "$geo" > "$dir/mesh.geo"
        gmsh -2 -format msh2 "$dir/mesh.geo" -o "$dir/plate.msh" > /dev/null 2>&1
        sed 's|^mesh .*|mesh plate.msh|' "tests/$name/case.txt" > "$dir/case.txt"
        ./fvm "$dir/case.txt" > /dev/null 2>&1 || { echo "FAIL $label: solver error ($var = $val)"; fail=1; rm -rf "$dir"; return; }
        errs+=("$(python3 "tests/${name%%/*}/check.py" "$model" "$dir/result.vtk" --tol 1e30 "$@" | sed -n 's/.*error \([^ ]*\).*/\1/p')")
    done
    rm -rf "$dir"
    printf '%-18s ' "$label"
    python3 - "$lo" "$hi" "${errs[@]}" <<'PY' || fail=1
import sys
lo, hi, e1, e2 = map(float, sys.argv[1:5])
r = e1 / e2
ok = lo <= r <= hi
print(f"{'PASS' if ok else 'FAIL'} error ratio {r:.2f} (expected {lo:g}..{hi:g}; errors {e1:.3e} -> {e2:.3e})")
sys.exit(0 if ok else 1)
PY
}

# Print the verdict and exit with the status. <what passed, e.g. "diffusion tests">
finish() {
    [[ $fail == 0 ]] && echo "all $1 passed" || echo "SOME $1 FAILED"
    exit $fail
}
