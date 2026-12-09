//! The command-line program as a user runs it.

use std::process::Command;

fn foldshift(args: &[&str], home: &std::path::Path) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_foldshift"))
        .args(args)
        .env("PSPLOT_HOME", home)
        .output()
        .unwrap()
}

#[test]
fn usage_errors_exit_with_2() {
    let h = std::env::temp_dir().join(format!("foldshift_cli_usage_{}", std::process::id()));
    for args in [
        &["compare", "a.zip"][..],
        &["compare", "--example"][..],
        &["sequence", "--bogus"][..],
        &["sequence", "--example", "--mark", "5"][..],
        &["frobnicate"][..],
    ] {
        let o = foldshift(args, &h);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(String::from_utf8_lossy(&o.stderr).starts_with("foldshift: "));
    }
    let o = foldshift(&["compare", "missing.zip", "other.zip", "--out", "x"], &h);
    assert_eq!(o.status.code(), Some(1));
    let o = foldshift(&["compare", "--help"], &h);
    assert!(o.status.success() && String::from_utf8_lossy(&o.stdout).contains("Usage:"));
    let _ = std::fs::remove_dir_all(&h);
}

#[test]
fn example_sequences_and_comparison() {
    let h = std::env::temp_dir().join(format!("foldshift_cli_run_{}", std::process::id()));
    let o = foldshift(&["sequence", "--example"], &h);
    assert!(o.status.success());
    let fasta = String::from_utf8(o.stdout).unwrap();
    assert_eq!(fasta.matches('>').count(), 2);
    assert!(fasta.starts_with(">BSCL2 reference NM_001122955.4\n"));
    assert!(String::from_utf8_lossy(&o.stderr).contains("p.(Ile326HisfsTer12)"));
    let out = h.join("out");
    let o = foldshift(
        &["compare", "--example", "--out", out.to_str().unwrap()],
        &h,
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    // a second run into the same folder is refused, so results never mix
    let again = foldshift(
        &["compare", "--example", "--out", out.to_str().unwrap()],
        &h,
    );
    assert_eq!(again.status.code(), Some(1));
    for f in [
        "overlay.jpeg",
        "distance_map.jpeg",
        "distance_profile.jpeg",
        "residue_distances.csv",
        "summary.json",
        "params.json",
    ] {
        assert!(out.join(f).is_file(), "{f}");
    }
    std::fs::remove_dir_all(&h).unwrap();
}
