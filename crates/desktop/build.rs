fn main() {
    // Tauri (icons, Windows resources, app context) only for the platforms with a window.
    let os = std::env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    if os == "windows" || os == "macos" {
        tauri_build::build();
    }
}
