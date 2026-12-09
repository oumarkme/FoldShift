---
title: Build from source
---

# Build FoldShift yourself

The [Releases page](https://github.com/oumarkme/FoldShift/releases) offers the desktop app for Windows x64, Windows
ARM64, and macOS Apple Silicon, and the command-line program `foldshift` for Linux x64. For any other computer, such as
an Intel Mac or Linux ARM64, build it from the source code. Only the released targets are built and tested by
continuous integration (CI).

There are two programs:

- `FoldShift`, the desktop app (crate `psplot_desktop`, built with [Tauri](https://tauri.app)): Windows and macOS only.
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
    cargo build --release --locked -p psplot_cli         # command line: target/release/foldshift
    cargo build --release --locked -p psplot_desktop     # desktop app (Windows, macOS): target/release/FoldShift

On Windows, `target\release\FoldShift.exe` is the whole app: copy it anywhere and start it. The Visual C++ runtime is
built in.

On macOS, a double-clickable app needs a bundle. With [Node.js](https://nodejs.org) installed:

    cd crates/desktop
    npx @tauri-apps/cli@2.13.0 build --bundles app

The app is `target/release/bundle/macos/FoldShift.app`, signed ad hoc.

## 3. Build for another platform

Add the target, then name it in the build. The linker for that target must be installed.

| Platform | Target | Program | Build on |
|---|---|---|---|
| Windows x64 | `x86_64-pc-windows-msvc` | both | Windows, or Linux with cargo-xwin |
| Windows ARM64 | `aarch64-pc-windows-msvc` | both | Windows, or Linux with cargo-xwin |
| macOS Apple Silicon | `aarch64-apple-darwin` | both | macOS |
| macOS Intel | `x86_64-apple-darwin` | both | macOS |
| Linux x64 | `x86_64-unknown-linux-musl` | `foldshift` | Linux (with `musl-tools`) |
| Linux ARM64 | `aarch64-unknown-linux-gnu` | `foldshift` | Linux ARM64 |

    rustup target add x86_64-apple-darwin
    cargo build --release --locked --target x86_64-apple-darwin -p psplot_cli

The program is then in `target/<target>/release/`.

### Windows programs from Linux or WSL

Install [cargo-xwin](https://github.com/rust-cross/cargo-xwin) (`cargo install cargo-xwin`) and the tools it asks for
(`clang`, `lld`), then run:

    scripts/build_windows.sh          # x64
    scripts/build_windows.sh arm64    # ARM64

The exe files are written to `dist/`.

## 4. Check the build

    cargo test --workspace --release --locked

The tests use the open data in `test/data` and need no internet connection. On Linux the desktop crate builds only a
stub, so no GTK or WebKit is needed.

The desktop app tests itself in a real window: start it with `FOLDSHIFT_SELFTEST` set to a file name, and it loads
the page, uploads the built-in example, compares it, checks the figures, writes a report to that file, and quits.

    FOLDSHIFT_SELFTEST=report.json FoldShift.app/Contents/MacOS/FoldShift    # macOS
    $env:FOLDSHIFT_SELFTEST="$pwd\report.json"; .\FoldShift.exe              # Windows PowerShell

The report lists each check; `"ok": true` means all passed.
