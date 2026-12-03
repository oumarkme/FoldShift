//! Names of simulated events on random proteins: the name must describe exactly the change that was made.
use psplot_core::compare::{
    changes_between, compare, name_changes, sequence_changes, unnamed_chains, Comparison, Options,
    SeqChange,
};

struct Rng(u64);
impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) as usize) % n
    }
    fn protein(&mut self, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| b"ARNDCQEGHILKFPSTWYVM"[self.below(20)])
            .collect()
    }
}

fn name(r: &[u8], k: &[u8]) -> Vec<SeqChange> {
    let numbers: Vec<i32> = (1..=r.len() as i32).collect();
    changes_between(r, k, &[], &numbers, false).unwrap_or_default()
}

/// Rebuild the case from the reference and the reported ranges.
fn rebuilt(r: &[u8], k: &[u8], found: &[SeqChange]) -> Vec<u8> {
    let (mut out, mut at) = (Vec::new(), 0);
    for c in found {
        out.extend_from_slice(&r[at..c.ref_span.0]);
        out.extend_from_slice(&k[c.case_span.0..c.case_span.1]);
        at = c.ref_span.1;
    }
    out.extend_from_slice(&r[at..]);
    out
}

#[test]
fn simulated_changes_get_one_correct_name() {
    let mut g = Rng(7);
    // (kind, trials, wrong)
    let mut tally = [
        ("substitution", 0, 0),
        ("deletion", 0, 0),
        ("duplication", 0, 0),
        ("insertion", 0, 0),
        ("stop gain", 0, 0),
        ("stop loss", 0, 0),
        ("frameshift", 0, 0),
    ];
    for trial in 0..7000 {
        let n = 60 + g.below(300);
        let r = g.protein(n);
        let kind = trial % 7;
        // half of the events lie within a few residues of an end
        let len = 1 + g.below(6);
        let at = match g.below(4) {
            0 => g.below(4),
            1 => n - len - g.below(4),
            _ => g.below(n - len),
        };
        let mut k = r.clone();
        let want = match kind {
            0 => {
                let new = g.protein(1)[0];
                if new == r[at] {
                    continue;
                }
                k[at] = new;
                "substitution"
            }
            1 => {
                k.drain(at..at + len);
                "del)"
            }
            2 => {
                let copy = r[at..at + len].to_vec();
                k.splice(at + len..at + len, copy);
                "dup)"
            }
            3 => {
                let at = at.max(1);
                let new = g.protein(len);
                k.splice(at..at, new);
                "ins"
            }
            4 => {
                k.truncate(at.max(1));
                "Ter)"
            }
            5 => {
                k.extend(g.protein(len));
                "extTer"
            }
            _ => {
                let at = at.clamp(1, n - 8);
                k.truncate(at);
                let tail = 4 + g.below(60);
                k.extend(g.protein(tail));
                if k[at] == r[at] {
                    continue;
                }
                "fsTer"
            }
        };
        let found = name(&r, &k);
        tally[kind].1 += 1;
        // every report must reproduce the case sequence
        assert_eq!(
            rebuilt(&r, &k, &found),
            k,
            "trial {trial}: {:?}",
            found.iter().map(|c| &c.label).collect::<Vec<_>>()
        );
        let one = found.len() == 1 && {
            let l = &found[0].label;
            match want {
                "substitution" => !l.contains("del") && !l.contains("Ter") && l.len() < 16,
                // an insertion may by chance repeat its neighbors and so be a duplication
                "ins" => l.contains("ins") || l.contains("dup") || l.contains("extTer"),
                "del)" => l.ends_with("del)") || l.ends_with("Ter)"),
                w => l.contains(w),
            }
        };
        if !one {
            tally[kind].2 += 1;
            if tally[kind].2 <= 3 {
                println!(
                    "{want} at {} len {len} of {n}: {:?}",
                    at + 1,
                    found.iter().map(|c| &c.label).collect::<Vec<_>>()
                );
            }
        }
    }
    println!("{tally:?}");
    for (kind, trials, wrong) in tally {
        // protein sequences alone are ambiguous in rare cases (chance identities)
        let allowed = if kind == "frameshift" {
            trials / 50
        } else {
            trials / 100
        };
        assert!(wrong <= allowed, "{kind}: {wrong} of {trials} misnamed");
    }
}

#[test]
fn indels_at_the_ends_keep_their_name() {
    let r = b"MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR";
    let del = |i: usize| {
        let mut k = r.to_vec();
        k.remove(i);
        name(r, &k)[0].label.clone()
    };
    assert_eq!(del(1), "p.(Val2del)");
    assert_eq!(del(2), "p.(Leu3del)");
    assert_eq!(del(140), "p.(Tyr141del)");
    let mut k = r.to_vec();
    k.insert(2, b'V');
    let dup = &name(r, &k)[0];
    assert_eq!(dup.label, "p.(Val2dup)");
    assert_eq!(dup.ref_res, [1]);
    let mut k = r.to_vec();
    k[29] = b'X';
    assert_eq!(name(r, &k)[0].label, "p.(Leu30Xaa)");
}

const HBA: &[u8] = b"MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR";

#[test]
fn frameshifts_with_very_short_tails() {
    let tail = |keep: usize, new: &[u8]| {
        let k = [&HBA[..keep], new].concat();
        let found = name(HBA, &k);
        assert_eq!(found.len(), 1);
        found[0].label.clone()
    };
    // HBA1 c.196del, c.164_165del and c.41dup
    assert_eq!(tail(65, b"R"), "p.(Ala66ArgfsTer2)");
    assert_eq!(tail(54, b"R"), "p.(Gln55ArgfsTer2)");
    assert_eq!(tail(14, b"LG"), "p.(Trp15LeufsTer3)");
}

/// A comparison whose sequences, chains and residue numbers are replaced, for the naming rules that need them.
fn made(
    r: &[(&str, &[u8], Vec<i32>)],
    k: &[(&str, &[u8], Vec<i32>)],
    plain_case: bool,
) -> Comparison {
    let zip = std::fs::read(format!(
        "{}/../../test/data/fold_hba_reference.zip",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let af = psplot_core::structure::load_any(&zip, "x.zip", None).unwrap();
    let mut c = compare(&af, &af, &Options::default()).unwrap();
    type Chains<'a> = [(&'a str, &'a [u8], Vec<i32>)];
    let build = |x: &Chains| {
        let seq: Vec<u8> = x.iter().flat_map(|q| q.1.to_vec()).collect();
        let chain: Vec<String> = x
            .iter()
            .flat_map(|q| vec![q.0.to_string(); q.1.len()])
            .collect();
        let numbers: Vec<i32> = x.iter().flat_map(|q| q.2.clone()).collect();
        (seq, chain, numbers)
    };
    let (rs, rc, rn) = build(r);
    let (ks, kc, kn) = build(k);
    c.pairs = psplot_core::compare::align_sequences(&rs, &ks, true);
    (c.ref_seq, c.case_seq) = (rs, ks);
    (c.ref_model.chain, c.case_model.chain) = (rc, kc);
    c.ref_num = psplot_core::compare::numbering(&rn);
    c.case_num = psplot_core::compare::numbering(&kn);
    (c.ref_model.resnums, c.case_model.resnums) = (rn, kn);
    c.paired_by_number = false;
    if plain_case {
        c.case_source = "structure file".into();
    }
    name_changes(&mut c);
    c
}

fn names(c: &Comparison) -> Vec<String> {
    sequence_changes(c).into_iter().map(|x| x.label).collect()
}

#[test]
fn several_chains_and_unresolved_residues() {
    let n = |len: usize| (1..=len as i32).collect::<Vec<_>>();
    let a = &HBA[..60];
    let b = &HBA[60..120];
    let mut b2 = b.to_vec();
    b2[5] = b'W';
    let whole = [("A", a, n(60)), ("B", b, n(60))];
    // the change is named in its own chain, also when the case lists the chains the other way round
    let swapped = made(&whole, &[("B", &b2, n(60)), ("A", a, n(60))], false);
    let want = format!("B:p.({}6Trp)", three(b[5]));
    assert_eq!(names(&swapped), std::slice::from_ref(&want));
    // one chain more in the case: it does not disturb the others
    let extra = made(
        &whole,
        &[("A", a, n(60)), ("B", &b2, n(60)), ("C", a, n(60))],
        false,
    );
    assert_eq!(names(&extra), std::slice::from_ref(&want));
    // residues that a plain file did not resolve are not a deletion, also inside a repeat and in a second chain
    for (from, to) in [(23usize, 27usize), (44, 50)] {
        let part = [&b[..from], &b[to..]].concat();
        let numbers: Vec<i32> = n(60)
            .into_iter()
            .filter(|&x| x <= from as i32 || x > to as i32)
            .collect();
        let c = made(&whole, &[("A", a, n(60)), ("B", &part, numbers)], true);
        assert!(names(&c).is_empty(), "{:?}", names(&c));
        let part = [&HBA[..from], &HBA[to..]].concat();
        let numbers: Vec<i32> = n(142)
            .into_iter()
            .filter(|&x| x <= from as i32 || x > to as i32)
            .collect();
        let one = made(&[("A", HBA, n(142))], &[("A", &part, numbers)], true);
        assert!(
            names(&one).is_empty() && unnamed_chains(&one).is_empty(),
            "{:?}",
            names(&one)
        );
    }
    // too many differences in one chain are reported for that chain
    let mut many = b.to_vec();
    for i in 0..15 {
        many[i * 4] = if many[i * 4] == b'W' { b'C' } else { b'W' };
    }
    let c = made(&whole, &[("A", a, n(60)), ("B", &many, n(60))], false);
    assert_eq!(unnamed_chains(&c), ["B"]);
}

fn three(c: u8) -> &'static str {
    let one = b"ARNDCQEGHILKMFPSTWYV";
    let all = "Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val";
    all.split(' ')
        .nth(one.iter().position(|&x| x == c).unwrap())
        .unwrap()
}

/// Two different chains cut from one real structure, written as PDB text in the given order and with the given letters.
fn two_chains(order: [(char, usize, usize); 2]) -> psplot_core::structure::AfResult {
    two_chains_at(order, 0.0)
}

/// `apart` moves chain C along x, so that two copies do not coincide.
fn two_chains_at(order: [(char, usize, usize); 2], apart: f64) -> psplot_core::structure::AfResult {
    let zip = std::fs::read(format!(
        "{}/../../test/data/fold_hba_reference.zip",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let af = psplot_core::structure::load_any(&zip, "x.zip", None).unwrap();
    let m = &af.models[af.best()];
    let seq = af.sequence.as_bytes();
    let (mut text, mut atom) = (String::new(), 0);
    for (letter, from, to) in order {
        for i in from..to {
            atom += 1;
            let name = three(seq[i]).to_uppercase();
            let [x, y, z] = m.ca[i];
            let x = if letter == 'C' { x + apart } else { x };
            text.push_str(&format!(
                "ATOM  {atom:>5}  CA  {name} {letter}{:>4}    {x:>8.3}{y:>8.3}{z:>8.3}  1.00 90.00           C\n",
                i - from + 1
            ));
        }
    }
    psplot_core::structure::load_any(text.as_bytes(), "x.pdb", None).unwrap()
}

#[test]
fn chains_are_paired_by_sequence_not_by_file_order() {
    let reference = two_chains([('A', 0, 70), ('B', 70, 142)]);
    // the same structure with the chains listed the other way round, with and without their letters swapped
    for order in [
        [('B', 70, 142), ('A', 0, 70)],
        [('A', 70, 142), ('B', 0, 70)],
    ] {
        let c = compare(&reference, &two_chains(order), &Options::default()).unwrap();
        assert_eq!(c.stats.aligned_residues, 142);
        assert!(
            c.stats.rmsd_all_aligned < 0.01,
            "{}",
            c.stats.rmsd_all_aligned
        );
        assert!(names(&c).is_empty(), "{:?}", names(&c));
    }
}

#[test]
fn copies_of_one_chain_keep_their_letters() {
    // two copies of the same piece, each with a different residue unresolved
    let make = |short: char| {
        let mut text_chains = [('A', 0usize, 70usize), ('C', 0, 70)];
        text_chains
            .iter_mut()
            .for_each(|q| q.2 -= usize::from(q.0 == short));
        two_chains_at(text_chains, 60.0)
    };
    let c = compare(&make('C'), &make('A'), &Options::default()).unwrap();
    assert!(
        c.stats.rmsd_all_aligned < 0.01,
        "{}",
        c.stats.rmsd_all_aligned
    );
}

#[test]
fn a_chain_does_not_take_its_own_fragment() {
    // a chain and its first 25 residues, listed with the letters exchanged in the case
    let reference = two_chains_at([('A', 0, 80), ('C', 0, 25)], 60.0);
    let case = two_chains_at([('C', 0, 80), ('A', 0, 25)], 0.0);
    let c = compare(&reference, &case, &Options::default()).unwrap();
    assert!(c.missing_in_case.is_empty() && c.extra_in_case.is_empty());
}
