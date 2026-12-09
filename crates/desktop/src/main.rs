// On Windows the app is a GUI program: no console window opens.
#![cfg_attr(windows, windows_subsystem = "windows")]
//! FoldShift desktop app (Windows, macOS). The page runs in a native window; its requests go to `psplot_service`
//! through the app's own URL scheme, so no network port is opened.

#[cfg(any(windows, target_os = "macos"))]
mod app;

#[cfg(any(windows, target_os = "macos"))]
fn main() {
    app::run();
}

#[cfg(not(any(windows, target_os = "macos")))]
fn main() {
    eprintln!(
        "The FoldShift window runs on Windows and macOS. On Linux, use the foldshift command (foldshift --help)."
    );
    std::process::exit(1);
}
