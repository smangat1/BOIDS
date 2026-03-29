#!/bin/zsh
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT_DIR"

if [[ "$(uname -s)" != "Darwin" ]]; then
  echo "This packaged launcher is for macOS."
  exit 1
fi

if [[ ! -x "$ROOT_DIR/biodiversity_boids" ]]; then
  echo "Could not find packaged executable: $ROOT_DIR/biodiversity_boids"
  exit 1
fi

exec "$ROOT_DIR/biodiversity_boids"
