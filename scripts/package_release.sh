#!/usr/bin/env bash
# Package clean RawHash2 release tarballs (source with submodules + portable binary).
# Usage:
#   scripts/package_release.sh [VERSION] [OUT_DIR]
#   scripts/package_release.sh 2.2 release_dist
# Environment toggles:
#   SKIP_SOURCE=1   skip building the submodule-complete source tarball
#   SKIP_BINARY=1   skip building the portable precompiled binary tarball
#   BUILD_SYSTEM=cmake|make  (default: cmake)
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VERSION="${1:-$(sed -n 's/^#define RH_VERSION "\([^"]*\)"/\1/p' "$ROOT_DIR/src/main.c")}"
OUT_DIR="${2:-$ROOT_DIR/release_dist}"
BUILD_SYSTEM="${BUILD_SYSTEM:-cmake}"
SKIP_SOURCE="${SKIP_SOURCE:-0}"
SKIP_BINARY="${SKIP_BINARY:-0}"

if [ -z "$VERSION" ]; then
    echo "[ERROR] Could not determine version from src/main.c" >&2
    exit 1
fi

mkdir -p "$OUT_DIR"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"

OS_NAME="$(uname -s)"
ARCH_NAME="$(uname -m)"
case "$OS_NAME" in
    Linux)  PLATFORM_OS="Linux" ;;
    Darwin) PLATFORM_OS="macOS" ;;
    *)      PLATFORM_OS="$OS_NAME" ;;
esac

echo "=== Packaging RawHash2 v${VERSION} (${PLATFORM_OS}-${ARCH_NAME}) -> ${OUT_DIR} ==="

# ---------------------------------------------------------------------------
# 1. Self-contained source tarball WITH populated submodules (no .git dirs)
# ---------------------------------------------------------------------------
if [ "$SKIP_SOURCE" != "1" ]; then
    SRC_STAGE="$(mktemp -d)"
    trap 'rm -rf "$SRC_STAGE"' EXIT

    SRC_DIR="$SRC_STAGE/RawHash2-${VERSION}"
    mkdir -p "$SRC_DIR"

    echo "[1/2] Exporting tracked repo files + submodules..."
    git -C "$ROOT_DIR" archive --format=tar HEAD | tar -x -C "$SRC_DIR"

    # Populate submodules from working tree (must be initialized via git submodule update --init)
    for sub in extern/zstd extern/kmer_models extern/slow5lib extern/hdf5; do
        if [ ! -e "$ROOT_DIR/$sub/.git" ] && [ ! -d "$ROOT_DIR/$sub/lib" ] && [ ! -d "$ROOT_DIR/$sub/src" ] && [ -z "$(ls -A "$ROOT_DIR/$sub" 2>/dev/null)" ]; then
            echo "[ERROR] Submodule $sub is empty. Run: git submodule update --init --recursive" >&2
            exit 1
        fi
        rm -rf "$SRC_DIR/$sub"
        mkdir -p "$SRC_DIR/$sub"
        git -C "$ROOT_DIR/$sub" archive --format=tar HEAD | tar -x -C "$SRC_DIR/$sub"
    done

    SRC_TAR="$OUT_DIR/RawHash2-${VERSION}.tar.gz"
    tar -C "$SRC_STAGE" -czf "$SRC_TAR" "RawHash2-${VERSION}"
    echo "Created source tarball: $SRC_TAR ($(du -h "$SRC_TAR" | cut -f1))"
    rm -rf "$SRC_STAGE"
    trap - EXIT
fi

# ---------------------------------------------------------------------------
# 2. Portable precompiled binary tarball (POD5 enabled, -DPORTABLE=ON)
# ---------------------------------------------------------------------------
if [ "$SKIP_BINARY" != "1" ]; then
    BIN_STAGE="$(mktemp -d)"
    trap 'rm -rf "$BIN_STAGE"' EXIT

    echo "[2/2] Building portable binary via ${BUILD_SYSTEM}..."
    if [ "$BUILD_SYSTEM" = "cmake" ]; then
        BUILD_DIR="$BIN_STAGE/build"
        EXTRA_CMAKE_ARGS=()
        if [ "$OS_NAME" = "Darwin" ]; then
            EXTRA_CMAKE_ARGS+=(-DCMAKE_OSX_DEPLOYMENT_TARGET=14.0)
        fi
        cmake -S "$ROOT_DIR" -B "$BUILD_DIR" \
            -DCMAKE_BUILD_TYPE=Release \
            -DPORTABLE=ON \
            -DENABLE_POD5=ON \
            -DENABLE_HDF5=OFF \
            -DENABLE_SLOW5=OFF \
            -DENABLE_GRPC=OFF \
            "${EXTRA_CMAKE_ARGS[@]}"
        JOBS="$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)"
        cmake --build "$BUILD_DIR" -j"$JOBS"
        BIN_PATH="$BUILD_DIR/src/rawhash2"
    else
        make -C "$ROOT_DIR" clean
        make -C "$ROOT_DIR" PORTABLE=1 -j"$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)"
        BIN_PATH="$ROOT_DIR/bin/rawhash2"
    fi

    # Smoke test version and help
    GOT_VER="$("$BIN_PATH" --version)"
    if [ "$GOT_VER" != "$VERSION" ]; then
        echo "[ERROR] Binary reports version '$GOT_VER' != expected '$VERSION'" >&2
        exit 1
    fi
    "$BIN_PATH" -h >/dev/null 2>&1 || true

    # Audit dynamic library links (ensure no cluster-specific paths leaked)
    echo "--- Dynamic library check ---"
    if command -v ldd >/dev/null 2>&1; then
        ldd "$BIN_PATH"
    elif command -v otool >/dev/null 2>&1; then
        otool -L "$BIN_PATH"
    fi

    PKG_NAME="RawHash2-${VERSION}-${PLATFORM_OS}-${ARCH_NAME}"
    PKG_DIR="$BIN_STAGE/$PKG_NAME"
    mkdir -p "$PKG_DIR/bin" "$PKG_DIR/extern"
    if [ "$BUILD_SYSTEM" = "cmake" ]; then
        cmake --install "$BUILD_DIR" --prefix "$PKG_DIR"
    else
        cp "$BIN_PATH" "$PKG_DIR/bin/rawhash2"
    fi
    chmod +x "$PKG_DIR/bin/rawhash2"
    # Bundle libpod5_format.so into lib/ if dynamically linked on Linux (POD5 0.3.49+)
    if command -v ldd >/dev/null 2>&1; then
        POD5_SO="$(ldd "$BIN_PATH" | awk '/libpod5_format\.so/ {print $3}' || true)"
        if [ -n "$POD5_SO" ] && [ -f "$POD5_SO" ]; then
            mkdir -p "$PKG_DIR/lib"
            cp -L "$POD5_SO" "$PKG_DIR/lib/"
            echo "Bundled shared library: $PKG_DIR/lib/$(basename "$POD5_SO")"
        fi
    fi
    cp "$ROOT_DIR/README.md" "$ROOT_DIR/LICENSE" "$PKG_DIR/"

    # Bundle pore models cleanly (no .git metadata)
    if [ -d "$ROOT_DIR/extern/local_kmer_models" ]; then
        cp -R "$ROOT_DIR/extern/local_kmer_models" "$PKG_DIR/extern/"
    fi
    if [ -d "$ROOT_DIR/extern/kmer_models" ] && [ -n "$(ls -A "$ROOT_DIR/extern/kmer_models" 2>/dev/null)" ]; then
        mkdir -p "$PKG_DIR/extern/kmer_models"
        if [ -e "$ROOT_DIR/extern/kmer_models/.git" ]; then
            git -C "$ROOT_DIR/extern/kmer_models" archive --format=tar HEAD | tar -x -C "$PKG_DIR/extern/kmer_models"
        else
            cp -R "$ROOT_DIR/extern/kmer_models/." "$PKG_DIR/extern/kmer_models/"
        fi
    fi

    BIN_TAR="$OUT_DIR/${PKG_NAME}.tar.gz"
    tar -C "$BIN_STAGE" -czf "$BIN_TAR" "$PKG_NAME"
    echo "Created binary tarball: $BIN_TAR ($(du -h "$BIN_TAR" | cut -f1))"
    rm -rf "$BIN_STAGE"
    trap - EXIT
fi

# ---------------------------------------------------------------------------
# 3. SHA256 checksums
# ---------------------------------------------------------------------------
(
    cd "$OUT_DIR"
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum RawHash2-*.tar.gz > SHA256SUMS.txt
    else
        shasum -a 256 RawHash2-*.tar.gz > SHA256SUMS.txt
    fi
)
echo "=== SHA256SUMS.txt ==="
cat "$OUT_DIR/SHA256SUMS.txt"
