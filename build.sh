#!/usr/bin/env bash
# Build the CUDA FVM solver.
#   ./build.sh          build ./fvm (with AmgX if third_party/AMGX/install exists)
#   ./build.sh amgx     download and build NVIDIA AmgX into third_party/AMGX (once, about 8 minutes, 1 GB),
#                       then build ./fvm with it ('pSolver amg' in SIMPLE cases)
#   ./build.sh clean    remove build/ and fvm (third_party/ is kept: delete it by hand to drop AmgX)
# Override defaults with env vars, e.g.  ARCH=-arch=sm_89 ./build.sh
#   AMGX_DIR=/path/to/amgx/install   use an AmgX installed elsewhere
#   NO_AMGX=1                        build without AmgX even if it is there
set -euo pipefail
cd "$(dirname "$0")"

CC=${CC:-gcc}
NVCC=${NVCC:-nvcc}
ARCH=${ARCH:--arch=native}
CFLAGS="-O2 -std=c99 -Wall -Wextra"

# AmgX: main branch at the commit this solver was tested with (the v2.5.0 release predates its CUDA 13 fixes)
AMGX_REPO=https://github.com/NVIDIA/AMGX.git
AMGX_COMMIT=91a8413 # "Fix CUDA 13 tuple compatibility", 2026-07-09
AMGX_SRC=third_party/AMGX

build_amgx() {
    if [[ ! -d "$AMGX_SRC/.git" ]]; then
        mkdir -p third_party
        git clone "$AMGX_REPO" "$AMGX_SRC"
    fi
    git -C "$AMGX_SRC" checkout --quiet "$AMGX_COMMIT"
    # GPU architecture of this machine, e.g. 8.9 -> 89; override with AMGX_ARCH=86 etc.
    local arch=${AMGX_ARCH:-$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -1 | tr -d '.')}
    local src; src=$(cd "$AMGX_SRC" && pwd)
    echo "building AmgX for sm_$arch in $AMGX_SRC (log: $AMGX_SRC/build.log)"
    cmake -S "$src" -B "$src/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES="$arch" \
        -DCMAKE_NO_MPI=ON -DCMAKE_INSTALL_PREFIX="$src/install" > "$src/build.log" 2>&1
    if ! cmake --build "$src/build" -j "${AMGX_JOBS:-8}" >> "$src/build.log" 2>&1 ||
        ! cmake --install "$src/build" >> "$src/build.log" 2>&1; then
        echo "error: AmgX build failed; see $AMGX_SRC/build.log" >&2
        exit 1
    fi
    echo "AmgX installed in $AMGX_SRC/install"
}

case "${1:-}" in
    clean)
        rm -rf build fvm
        echo "cleaned"
        exit 0
        ;;
    amgx) build_amgx ;;
    "") ;;
    *)
        echo "usage: ./build.sh [amgx | clean]" >&2
        exit 1
        ;;
esac

AMGX_DIR=${AMGX_DIR:-}
if [[ -z "$AMGX_DIR" && -f "$AMGX_SRC/install/lib/libamgxsh.so" ]]; then
    AMGX_DIR=$(cd "$AMGX_SRC/install" && pwd)
fi
[[ -n "${NO_AMGX:-}" ]] && AMGX_DIR=""
CUFLAGS="" LIBS=""
if [[ -n "$AMGX_DIR" ]]; then
    CUFLAGS="-DUSE_AMGX -I$AMGX_DIR/include"
    LIBS="-L$AMGX_DIR/lib -lamgxsh -Xlinker -rpath=$AMGX_DIR/lib"
fi

rm -rf build && mkdir -p build
objs=()
# every .c / .cu under src/ is picked up automatically; solvers find the shared headers through -Isrc/solver/common
while IFS= read -r f; do
    o="build/$(echo "${f#src/}" | tr '/' '_').o"
    case "$f" in
        *.cu) $NVCC -O2 $ARCH -Isrc/solver/common $CUFLAGS -c "$f" -o "$o" ;;
        *.c) $CC $CFLAGS -c "$f" -o "$o" ;;
    esac
    objs+=("$o")
done < <(find src -name '*.c' -o -name '*.cu' | sort)
$NVCC -o fvm "${objs[@]}" -lcusparse -lcublas $LIBS
echo "built ./fvm${AMGX_DIR:+ (with AmgX)}"
