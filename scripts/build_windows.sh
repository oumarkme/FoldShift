#!/usr/bin/env bash
# Cross-compiles the Windows app from Linux with cargo-xwin. The Visual C++ runtime is linked in statically
# (+crt-static), so the exe needs nothing installed.
# Usage: CARGO_TARGET_DIR=<local dir> scripts/build_windows.sh [x64] [arm64]   (default x64)
# Writes dist/FoldShift_v<version>_windows_<arch>.exe; dist/ keeps only the current version.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
mkdir -p dist
[ $# -gt 0 ] || set -- x64
for tag in "$@"; do
  case $tag in
    x64) target=x86_64-pc-windows-msvc ;;
    arm64) target=aarch64-pc-windows-msvc ;;
    *) echo "Unknown architecture: $tag (use x64 or arm64)" >&2; exit 1 ;;
  esac
  rustup target add "$target" >/dev/null 2>&1 || true
  RUSTFLAGS="-C target-feature=+crt-static --remap-path-prefix=$root=/src --remap-path-prefix=$HOME=/home" \
    cargo xwin build --release --locked --target "$target" -p psplot_app
  out="dist/FoldShift_v${version}_windows_${tag}.exe"
  cp "${CARGO_TARGET_DIR:-target}/$target/release/FoldShift.exe" "$out"
  (cd dist && sha256sum "$(basename "$out")" > "$(basename "$out").sha256")
  ls -la "$out"
done
# remove builds of other versions
for old in dist/FoldShift_v*_windows_*; do
  case $old in "dist/FoldShift_v${version}_windows_"*) ;; *) rm -f -- "$old" ;; esac
done
