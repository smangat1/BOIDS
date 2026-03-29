#!/bin/zsh
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT_DIR"

if [[ "$(uname -s)" != "Darwin" ]]; then
  echo "This launcher is for macOS."
  exit 1
fi

ARCH="$(uname -m)"
CFG_PRESET="macos-arm64-vcpkg"
BUILD_PRESET="build"
if [[ "$ARCH" != "arm64" ]]; then
  CFG_PRESET="macos-x64-vcpkg"
  BUILD_PRESET="build-x64-mac"
fi

echo "Using configure preset: $CFG_PRESET"
echo "Using build preset:     $BUILD_PRESET"

cmake --preset "$CFG_PRESET"
cmake --build --preset "$BUILD_PRESET" -j

exec "$ROOT_DIR/build/biodiversity_boids"
