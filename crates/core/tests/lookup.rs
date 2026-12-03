//! How IDs are read, and selenocysteine (offline).
use psplot_core::transcript::{is_accession, is_ensembl, read_ds_cache, read_query, verify};
use psplot_core::variants::{apply_variants, Transcript};

#[test]
fn copied_forms_are_read() {
    for (typed, id, variant) in [
        (" nm_000558.5 ", "NM_000558.5", None),
        ("NM000558.5", "NM_000558.5", None),
        ("NM_000558.5\u{200b}", "NM_000558.5", None),
        ("NM_000558.5 (HBA1)", "NM_000558.5", None),
        (
            "NM_000558.5(HBA1):c.179G>A",
            "NM_000558.5",
            Some("c.179G>A"),
        ),
        (
            "NM_001122955.4(BSCL2):c.974dup (p.Ile326fs)",
            "NM_001122955.4",
            Some("c.974dup (p.Ile326fs)"),
        ),
        ("enst00000320868.9", "ENST00000320868.9", None),
        ("p69905", "P69905", None),
    ] {
        let (a, v) = read_query(typed);
        assert_eq!((a.as_str(), v.as_deref()), (id, variant), "{typed:?}");
    }
    for ok in ["ENST00000320868", "ENST00000320868.9"] {
        assert!(is_ensembl(ok) && !is_accession(ok), "{ok}");
    }
    assert!(is_accession("NM_000558") && is_accession("NM_000558.5"));
    for other in [
        "NR_046018.2",
        "XM_005252.1",
        "NP_000549.1",
        "ENSP00000322421",
        "ENSMUST00000000001",
        "ENSG00000206172",
        "ENST00000320868.",
        "P69905",
        "HBA1",
    ] {
        assert!(!is_accession(other) && !is_ensembl(other), "{other}");
    }
}

/// ATG TGC TGA(Sec) AAA TAA, with two untranslated bases in front.
fn seleno() -> Transcript {
    Transcript {
        accession: "x".into(),
        gene: String::new(),
        definition: String::new(),
        mrna: b"CCATGTGCTGAAAATAAGG".to_vec(),
        cds_start: 2,
        cds_end: 17,
        protein: "MCUK".into(),
    }
}

#[test]
fn selenocysteine_is_kept_where_it_stays_in_frame() {
    let case = |v: &str| apply_variants(&seleno(), &[v.to_string()]).unwrap().protein;
    assert_eq!(case("c.10A>G"), "MCUE");
    assert_eq!(case("c.3_4insGGG"), "MGCUK"); // moved, still in frame
    assert_eq!(case("c.9A>T"), "MCCK"); // the codon itself is changed
    assert_eq!(case("c.6C>A"), "M"); // a new stop in front of it
}

#[test]
fn a_cached_record_cut_at_a_stop_inside_the_cds_is_not_used() {
    assert!(read_ds_cache("x", "G\t2\t17\td\nCCATGTGCTGAAAATAAGG\n").is_none());
    assert!(read_ds_cache("x", "G\t2\t17\td\nCCATGTGCTGGAAATAAGG\n").is_some());
}

#[test]
fn only_a_complete_transcript_of_the_asked_version_passes() {
    let t = seleno_as("ENST00000000001.3");
    assert!(verify(&t, "ENST00000000001.3").is_ok() && verify(&t, "ENST00000000001").is_ok());
    // another version is never accepted in place of the one asked for
    assert!(verify(&t, "ENST00000000001.4").is_err());
    let mut open_end = seleno_as("x.3");
    open_end.cds_end -= 3;
    assert!(verify(&open_end, "x.3").is_err());
    let mut no_met = seleno_as("x.3");
    no_met.protein = "VCUK".into();
    assert!(verify(&no_met, "x.3").is_err());
}

fn seleno_as(accession: &str) -> Transcript {
    let mut t = seleno();
    t.accession = accession.into();
    t
}

#[test]
fn nothing_typed_with_the_id_is_dropped() {
    for (typed, variant) in [
        ("NM_000558.5 c.179G>A", "c.179G>A"),
        ("NM_000558.5(HBA1)\tc.179G>A", "c.179G>A"),
        (
            "NM_000558.5:c.179G>A (p.Gly60Asp), c.207C>G",
            "c.179G>A (p.Gly60Asp), c.207C>G",
        ),
        ("NM_000558.5 abc", "abc"),
        ("NM_000558.5 (c.4G>A)", "(c.4G>A)"),
    ] {
        let (id, v) = read_query(typed);
        assert_eq!(
            (id.as_str(), v.as_deref()),
            ("NM_000558.5", Some(variant)),
            "{typed:?}"
        );
    }
    let one = |v: &str| apply_variants(&seleno(), &[v.to_string()]);
    assert!(one("c.10A>G (p.(Lys4Glu))").is_ok() && one("c.10A>G (p.Lys4Glu)").is_ok());
    assert!(one("c.10A>G  (p.Lys4Glu)").is_ok() && one("c.10A>G\u{a0}(p.Lys4Glu)").is_ok());
    assert!(one("c.10A>G (p.Lys4Glu) c.6C>A").is_err() && one("c.10A>G c.6C>A").is_err());
    assert!(one("p.Lys4_Cys2del").is_err() && one("c.1_15del").is_err());
}

#[test]
fn an_unchanged_non_atg_start_is_not_a_start_loss() {
    let mut t = seleno();
    t.mrna[2..5].copy_from_slice(b"CTG");
    let r = apply_variants(&t, &["c.10A>G".to_string()]).unwrap();
    assert_eq!((r.protein.as_str(), r.start_loss), ("MCUE", false));
}
