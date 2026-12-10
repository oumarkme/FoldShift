---
title: Build from source
---

# Build FoldShift yourself

The [Releases page](https://github.com/oumarkme/FoldShift/releases) offers the app for Windows x64, Windows
ARM64, and macOS Apple Silicon, and the command-line program `foldshift` for Linux x64. For any other computer, such as
an Intel Mac or Linux ARM64, build it from the source code. Only the released targets are built and tested by
continuous integration (CI).

There are two programs:

- `FoldShift`, the app (crate `psplot_app`): a local server on 127.0.0.1 whose page opens in the web browser. It builds
  on any system; releases offer it for Windows and macOS.
- `foldshift`, the command line (crate `psplot_cli`): any system with Rust, including Linux.

## 1. What you need

- [Git](https://git-scm.com/downloads).
- Rust, installed with [rustup](https://rustup.rs/). The file `rust-toolchain.toml` selects the version, and rustup
  downloads it on the first build.
- A C linker for your system:
  - Windows: "Build Tools for Visual Studio" with the "Desktop development with C++" workload. For ARM64, also select the
    ARM64 build tools.
  - macOS: `xcode-select --install`.
  - Linux (Debian or Ubuntu): `sudo apt install build-essential`. Other distributions have the same
    packages under similar names.

## 2. Build on the computer that will run it

    git clone https://github.com/oumarkme/FoldShift.git
    cd FoldShift
    cargo build --release --locked -p psplot_cli    # command line: target/release/foldshift
    cargo build --release --locked -p psplot_app    # app: target/release/FoldShift

The app is one file: copy it anywhere and start it. On Windows, build it with
`RUSTFLAGS="-C target-feature=+crt-static"` so that the Visual C++ runtime is built in. On macOS, the release wraps it
in `FoldShift.app` (see the Package step in `.github/workflows/release.yml`); the plain file also works when started
from Terminal.

## 3. Build for another platform

Add the target, then name it in the build. The linker for that target must be installed.

| Platform | Target | Build on |
|---|---|---|
| Windows x64 | `x86_64-pc-windows-msvc` | Windows, or Linux with cargo-xwin |
| Windows ARM64 | `aarch64-pc-windows-msvc` | Windows, or Linux with cargo-xwin |
| macOS Apple Silicon | `aarch64-apple-darwin` | macOS |
| macOS Intel | `x86_64-apple-darwin` | macOS |
| Linux x64 | `x86_64-unknown-linux-musl` | Linux (with `musl-tools`) |
| Linux ARM64 | `aarch64-unknown-linux-gnu` | Linux ARM64 |

    rustup target add x86_64-apple-darwin
    cargo build --release --locked --target x86_64-apple-darwin -p psplot_app

The program is then in `target/<target>/release/`.

### Windows programs from Linux or WSL

Install [cargo-xwin](https://github.com/rust-cross/cargo-xwin) (`cargo install cargo-xwin`) and the tools it asks for
(`clang`, `lld`), then run:

    scripts/build_windows.sh          # x64
    scripts/build_windows.sh arm64    # ARM64

The exe files are written to `dist/`.

## 4. Check the build

    cargo test --workspace --release --locked

The tests use the open data in `test/data` and need no internet connection.

`scripts/check_outputs.sh` runs fixed comparisons through a built app and keeps every output. Two builds give the
same results when `diff -r` of their output folders shows nothing; the release CI requires this for all four platforms,
with Linux as the reference.

    scripts/check_outputs.sh target/release/FoldShift /tmp/outputs-new

On Windows, `crates/app/tests/page_test.ps1` tests the page of a built exe in Microsoft Edge (files chosen from disk,
Compare, figures, Reset, quitting when the page closes):

    powershell -File crates\app\tests\page_test.ps1 FoldShift.exe <reference zip> <case zip> <empty folder>
