---
title: Build from source
---

# Build FoldShift yourself

The [Releases page](https://github.com/oumarkme/FoldShift/releases) offers two programs: Windows x64 (AMD64) and macOS
Apple Silicon. For any other computer, such as Linux, Windows ARM64, or an Intel Mac, build the program from the source
code. Only the two released targets are built by continuous integration (CI); the others are not tested.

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
    cargo build --release --locked -p psplot

The program is `target/release/FoldShift` (`target\release\FoldShift.exe` on Windows). Copy it anywhere and start it.

On Windows, this command in PowerShell, before the build, makes a program that does not need the Microsoft C runtime to
be installed:

    $env:RUSTFLAGS = "-C target-feature=+crt-static"

## 3. Build for another platform

Add the target, then name it in the build. The linker for that target must be installed.

| Platform | Target | Build on |
|---|---|---|
| Windows x64 | `x86_64-pc-windows-msvc` | Windows, or Linux with cargo-xwin |
| Windows ARM64 | `aarch64-pc-windows-msvc` | Windows, or Linux with cargo-xwin |
| macOS Apple Silicon | `aarch64-apple-darwin` | macOS |
| macOS Intel | `x86_64-apple-darwin` | macOS |
| Linux x64 | `x86_64-unknown-linux-gnu` | Linux |
| Linux ARM64 | `aarch64-unknown-linux-gnu` | Linux ARM64 |

    rustup target add x86_64-apple-darwin
    cargo build --release --locked --target x86_64-apple-darwin -p psplot

The program is then in `target/<target>/release/`.

### Windows programs from Linux or WSL

Install [cargo-xwin](https://github.com/rust-cross/cargo-xwin) (`cargo install cargo-xwin`) and the tools it asks for,
then run:

    scripts/build_windows.sh          # x64
    scripts/build_windows.sh arm64    # ARM64

The exe files are written to `dist/`.

## 4. Container for a shared server

    docker build -t foldshift .

See [server mode](SERVER.md) for the settings.

## 5. Check the build

    cargo test --workspace --release --locked

The tests use the open data in `test/data` and need no internet connection.
