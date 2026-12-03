//! NCBI RefSeq and Ensembl transcripts (cached on disk) and user-pasted sequences.

use crate::variants::{translate, Transcript, VariantError};
use std::path::{Path, PathBuf};

fn err<T>(m: impl Into<String>) -> Result<T, VariantError> {
    Err(VariantError(m.into()))
}

/// Parse a GenBank flat file with one CDS (location `a..b`, no join).
pub fn parse_genbank(text: &str) -> Result<Transcript, VariantError> {
    let mut version = String::new();
    let mut definition = String::new();
    let mut gene = String::new();
    let mut cds: Option<(usize, usize)> = None;
    let mut translation = String::new();
    let mut seq = Vec::new();
    let mut section = "";
    let mut in_def = false;
    let mut in_cds = false;
    let mut in_trans = false;
    for line in text.lines() {
        if let Some(r) = line.strip_prefix("VERSION") {
            version = r.split_whitespace().next().unwrap_or("").to_string();
        }
        if let Some(r) = line.strip_prefix("DEFINITION") {
            definition = r.trim().to_string();
            in_def = true;
            continue;
        }
        if in_def {
            if line.starts_with(' ') {
                definition.push(' ');
                definition.push_str(line.trim());
                continue;
            }
            in_def = false;
        }
        if line.starts_with("FEATURES") {
            section = "features";
            continue;
        }
        if line.starts_with("ORIGIN") {
            section = "origin";
            continue;
        }
        if line.starts_with("//") {
            break;
        }
        match section {
            "features" => {
                if line.len() > 5 && !line.starts_with("      ") && line.starts_with("     ") {
                    // a new feature key
                    in_cds = line[5..].starts_with("CDS");
                    in_trans = false;
                    if in_cds && cds.is_none() {
                        let loc = line[5..].trim_start_matches("CDS").trim();
                        if loc.contains("join") || loc.contains("complement") {
                            return err("This transcript has a complex CDS location (join or complement), which is not supported.");
                        }
                        if loc.contains(['<', '>']) {
                            return err("The coding sequence of this record is incomplete, so variants cannot be placed on it reliably.");
                        }
                        let mut it = loc.split("..");
                        let a: usize = it.next().and_then(|x| x.parse().ok()).unwrap_or(0);
                        let b: usize = it.next().and_then(|x| x.parse().ok()).unwrap_or(0);
                        if a == 0 || b < a {
                            return err("Could not read the CDS location.");
                        }
                        cds = Some((a - 1, b));
                    } else {
                        in_cds = false;
                    }
                } else if in_cds {
                    let t = line.trim();
                    if let Some(v) = t.strip_prefix("/gene=") {
                        if gene.is_empty() {
                            gene = v.trim_matches('"').to_string();
                        }
                    } else if let Some(v) = t.strip_prefix("/translation=") {
                        translation = v.trim_matches('"').to_string();
                        in_trans = !v.ends_with('"') || v.len() == 1;
                    } else if in_trans {
                        translation.push_str(t.trim_end_matches('"'));
                        if t.ends_with('"') {
                            in_trans = false;
                        }
                    }
                }
            }
            "origin" => {
                seq.extend(
                    line.bytes()
                        .filter(|b| b.is_ascii_alphabetic())
                        .map(|b| b.to_ascii_uppercase()),
                );
            }
            _ => {}
        }
    }
    if !text.lines().any(|l| l.trim_end() == "//") {
        return err("The downloaded record is cut off. Try again.");
    }
    let Some((s, e)) = cds else {
        return err("This transcript has no CDS (non-coding RNA).");
    };
    if e > seq.len() {
        return err("The CDS lies outside the sequence in the downloaded record.");
    }
    Ok(Transcript {
        accession: version,
        gene,
        definition,
        mrna: seq,
        cds_start: s,
        cds_end: e,
        protein: translation,
    })
}

/// NCBI RefSeq mRNA accession, such as NM_000558.5 or NM_000558.
pub fn is_accession(s: &str) -> bool {
    let (head, version) = match s.split_once('.') {
        Some((h, v)) => (h, Some(v)),
        None => (s, None),
    };
    head.strip_prefix("NM_").is_some_and(digits) && version.is_none_or(digits)
}

/// One client for every lookup, so that a connection is made once and used again: setting up a connection can take
/// longer than all the requests on it (1.7 s to Ensembl from Taiwan).
fn agent() -> ureq::Agent {
    use std::sync::OnceLock;
    use std::time::Duration;
    static AGENT: OnceLock<ureq::Agent> = OnceLock::new();
    AGENT
        .get_or_init(|| {
            let b = ureq::Agent::config_builder()
                .timeout_connect(Some(Duration::from_secs(6)))
                .timeout_global(Some(Duration::from_secs(20)))
                .max_idle_connections(8)
                .max_idle_connections_per_host(4)
                .max_idle_age(Duration::from_secs(120));
            // Windows and macOS: the operating system's TLS (only that provider is compiled in; the
            // default provider would panic). Linux (development): rustls.
            #[cfg(any(windows, target_os = "macos"))]
            let b = b.tls_config(
                ureq::tls::TlsConfig::builder()
                    .provider(ureq::tls::TlsProvider::NativeTls)
                    .build(),
            );
            b.build().into()
        })
        .clone()
}

/// Backup source for NM_ IDs: the NCBI Datasets API (CDS range from the transcript report, mRNA from the gene's FASTA).
fn datasets(accession: &str) -> Result<Transcript, String> {
    use std::io::Read;
    let a = agent();
    let base = "https://api.ncbi.nlm.nih.gov/datasets/v2/gene";
    let rep: serde_json::Value = serde_json::from_str(
        &a.get(&format!("{base}/accession/{accession}/product_report"))
            .call()
            .map_err(|e| e.to_string())?
            .body_mut()
            .read_to_string()
            .map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    let prod = rep["reports"][0]["product"].clone();
    let gene_id = prod["gene_id"].as_str().ok_or("no gene id")?.to_string();
    let symbol = prod["symbol"].as_str().unwrap_or("").to_string();
    let t = prod["transcripts"]
        .as_array()
        .and_then(|v| {
            v.iter()
                .find(|t| t["accession_version"].as_str() == Some(accession))
        })
        .ok_or("transcript not in the report")?;
    let r = &t["cds"]["range"][0];
    let num = |k: &str| r[k].as_str().and_then(|x| x.parse::<usize>().ok());
    let (b, e) = (num("begin").ok_or("no CDS")?, num("end").ok_or("no CDS")?);
    if b == 0 || e < b {
        return Err("bad CDS range".into());
    }
    let bytes = a
        .get(&format!(
            "{base}/id/{gene_id}/download?include_annotation_type=FASTA_RNA&filename=g.zip"
        ))
        .call()
        .map_err(|e| e.to_string())?
        .body_mut()
        .read_to_vec()
        .map_err(|e| e.to_string())?;
    let mut z = zip::ZipArchive::new(std::io::Cursor::new(bytes)).map_err(|e| e.to_string())?;
    let mut txt = String::new();
    z.by_name("ncbi_dataset/data/rna.fna")
        .map_err(|e| e.to_string())?
        .read_to_string(&mut txt)
        .map_err(|e| e.to_string())?;
    let mut mrna = Vec::new();
    let mut on = false;
    for l in txt.lines() {
        if let Some(h) = l.strip_prefix('>') {
            on = h.split_whitespace().next() == Some(accession);
        } else if on {
            mrna.extend(l.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if mrna.is_empty() || e > mrna.len() {
        return Err("sequence missing or shorter than the CDS".into());
    }
    let (protein, _) = translate(&mrna, b - 1);
    if !protein.starts_with('M') {
        return Err("a start codon other than ATG (the GenBank record is needed)".into());
    }
    if !whole(&protein, b - 1, e) {
        return Err("a stop codon inside the CDS (selenocysteine or a frameshifted CDS)".into());
    }
    let name = t["name"].as_str().unwrap_or("");
    Ok(Transcript {
        accession: accession.to_string(),
        gene: symbol.clone(),
        definition: format!("{symbol}, {name} ({accession})"),
        mrna,
        cds_start: b - 1,
        cds_end: e,
        protein,
    })
}

fn download(accession: &str) -> Result<String, VariantError> {
    let url = format!(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={accession}&rettype=gb&retmode=text&tool=foldshift"
    );
    agent()
        .get(&url)
        .call()
        .and_then(|mut r| r.body_mut().read_to_string())
        .map_err(|e| VariantError(e.to_string()))
}

/// What was typed in the ID box: the accession, and a variant if one was pasted with it. Reads copied forms such as
/// `NM_001122955.4(BSCL2):c.974dup (p.Ile326fs)`, lower case, a missing underscore, and invisible characters.
pub fn read_query(text: &str) -> (String, Option<String>) {
    let clean: String = text
        .chars()
        .filter(|c| !matches!(c, '\u{200b}'..='\u{200f}' | '\u{2060}' | '\u{feff}'))
        .collect();
    let clean = clean.trim();
    let end = clean
        .find(|c: char| c.is_whitespace() || c == ':' || c == '(')
        .unwrap_or(clean.len());
    let mut id = clean[..end].to_ascii_uppercase();
    if id
        .strip_prefix("NM")
        .is_some_and(|d| d.starts_with(|c: char| c.is_ascii_digit()))
    {
        id.insert(2, '_');
    }
    // after the ID: a gene name in parentheses, then anything else is a variant (and is checked as one)
    let mut rest = clean[end..].trim_start();
    if rest.starts_with('(') && !rest.starts_with("(p.") && !rest.starts_with("(c.") {
        rest = rest.split_once(')').map_or("", |x| x.1).trim_start();
    }
    let rest = rest.strip_prefix(':').unwrap_or(rest).trim();
    (id, (!rest.is_empty()).then(|| rest.to_string()))
}

fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}

/// Ensembl human transcript ID, such as ENST00000320868 or ENST00000320868.9.
pub fn is_ensembl(s: &str) -> bool {
    let (head, version) = match s.split_once('.') {
        Some((h, v)) => (h, Some(v)),
        None => (s, None),
    };
    head.strip_prefix("ENST")
        .is_some_and(|d| d.len() == 11 && digits(d))
        && version.is_none_or(digits)
}

/// The server answered that there is no such record.
fn not_found(error: &str) -> bool {
    error.contains("status: 400") || error.contains("status: 404")
}

/// The answer of `url`. A request that fails or has not answered after `patience` is sent once more, and the first good
/// answer is used: single slow answers of the servers are common.
fn fetch(url: String, patience: std::time::Duration) -> Result<String, String> {
    use std::sync::mpsc;
    use std::time::{Duration, Instant};
    let (tx, rx) = mpsc::channel();
    let send = move |tx: mpsc::Sender<Result<String, String>>, url: String| {
        std::thread::spawn(move || {
            let answer = agent()
                .get(&url)
                .call()
                .and_then(|mut r| r.body_mut().read_to_string())
                .map_err(|e| e.to_string());
            let _ = tx.send(answer);
        });
    };
    send(tx.clone(), url.clone());
    let started = Instant::now();
    let (mut again, mut failed, mut last) = (Some(tx), 0, String::from("no answer in time"));
    while started.elapsed() < Duration::from_secs(20) {
        if failed > 0 || started.elapsed() >= patience {
            if let Some(tx) = again.take() {
                send(tx, url.clone());
            }
        }
        match rx.recv_timeout(Duration::from_millis(50)) {
            Ok(Ok(text)) => return Ok(text),
            Ok(Err(e)) => {
                // "not found" does not get better by asking again
                if not_found(&e) {
                    return Err(e);
                }
                failed += 1;
                last = e;
                if failed == 2 {
                    break;
                }
            }
            Err(mpsc::RecvTimeoutError::Disconnected) => break,
            Err(mpsc::RecvTimeoutError::Timeout) => {}
        }
    }
    Err(last)
}

const MITOCHONDRIAL: &str = "Mitochondrial genes are not supported: they use another genetic code and m. variant names. Paste the protein sequence instead.";

/// Ensembl REST: cDNA, CDS (located inside the cDNA) and the gene name of one transcript. The service has the current
/// version only, and the accession returned carries that version.
fn ensembl_rest(stem: &str) -> Result<Transcript, VariantError> {
    let ask = |path: String| {
        std::thread::spawn(move || {
            fetch(
                format!("https://rest.ensembl.org/{path}"),
                std::time::Duration::from_millis(3500),
            )
        })
    };
    let wait = |h: std::thread::JoinHandle<Result<String, String>>| {
        let answer = h
            .join()
            .unwrap_or_else(|_| Err("stopped unexpectedly".into()));
        answer.map_err(|e| {
            VariantError(if not_found(&e) {
                format!("Ensembl has no transcript {stem}. Check the number.")
            } else {
                format!("Could not get {stem} from Ensembl ({e}). Try again, use the NM_ ID, or paste the sequence.")
            })
        })
    };
    let seq = |kind: &str| {
        ask(format!(
            "sequence/id/{stem}?type={kind};content-type=text/plain"
        ))
    };
    let lookup = ask(format!("lookup/id/{stem}?content-type=application/json"));
    let (cdna, cds) = (seq("cdna"), seq("cds"));
    let upper = |t: String| t.trim().to_ascii_uppercase().into_bytes();
    let (mrna, cds) = (upper(wait(cdna)?), upper(wait(cds)?));
    let info: serde_json::Value = serde_json::from_str(&wait(lookup)?).unwrap_or_default();
    if info["seq_region_name"].as_str() == Some("MT") {
        return err(MITOCHONDRIAL);
    }
    let accession = info["version"]
        .as_u64()
        .map_or(stem.to_string(), |v| format!("{stem}.{v}"));
    let name = info["display_name"].as_str().unwrap_or("").to_string();
    let gene = name
        .rsplit_once('-')
        .map_or(name.clone(), |x| x.0.to_string());
    if mrna.len() < 10 || cds.len() < 3 || !mrna.iter().all(u8::is_ascii_uppercase) {
        return err(format!("Ensembl has no coding sequence for {stem}."));
    }
    let Some(start) = mrna.windows(cds.len()).position(|w| w == cds.as_slice()) else {
        return err("The coding sequence was not found inside the transcript.");
    };
    let (mut protein, _) = translate(&mrna, start);
    if !whole(&protein, start, start + cds.len()) {
        // a stop codon inside the CDS: selenocysteine, which Ensembl's own protein sequence shows as U
        protein = upper(wait(seq("protein"))?)
            .iter()
            .map(|&b| b as char)
            .collect();
        if !whole(&protein, start, start + cds.len()) {
            return err(format!("The coding sequence of {stem} has a stop codon inside; paste the protein sequence instead."));
        }
    }
    Ok(Transcript {
        accession: accession.clone(),
        gene,
        definition: format!("{name} ({accession}, Ensembl)"),
        mrna,
        cds_start: start,
        cds_end: start + cds.len(),
        protein,
    })
}

/// Ensembl: the current release only, as the genome browser shows it. An ID with a version is answered with that
/// version or not at all, because c. positions can differ between versions.
fn ensembl(id: &str) -> Result<Transcript, VariantError> {
    let (stem, wanted) = match id.split_once('.') {
        Some((s, v)) => (s, Some(v)),
        None => (id, None),
    };
    let t = ensembl_rest(stem)?;
    if wanted.is_some() && t.accession != id {
        return err(format!(
            "{id} is not the current Ensembl version; Ensembl now has {}. Older versions are not looked up, and positions can differ between versions.",
            t.accession
        ));
    }
    Ok(t)
}

/// The result is the transcript that was asked for, with a complete coding sequence.
pub fn verify(t: &Transcript, id: &str) -> Result<(), VariantError> {
    let same = if id.contains('.') {
        t.accession == id
    } else {
        t.accession.split('.').next() == Some(id)
    };
    if !same {
        return err(format!(
            "{id} was asked for, but the database answered with {}.",
            t.accession
        ));
    }
    let (start, end) = (t.cds_start, t.cds_end);
    let complete = start + 3 <= end
        && end <= t.mrna.len()
        && (end - start).is_multiple_of(3)
        && [b"TAA", b"TAG", b"TGA"]
            .iter()
            .any(|s| &t.mrna[end - 3..end] == *s)
        && t.protein.len() * 3 + 3 == end - start
        && !t.protein.contains('X')
        && t.protein.starts_with('M')
        // an Ensembl CDS that begins with the transcript is usually cut off at its 5' end
        && (!id.starts_with("ENST") || start > 0);
    if !complete {
        return err(format!(
            "The coding sequence of {id} is incomplete or irregular (for Ensembl also: no ATG start, or nothing in front of it), so variants cannot be placed on it reliably. Use the NM_ ID or another transcript, or paste the sequence."
        ));
    }
    Ok(())
}

/// A looked-up Ensembl transcript as kept on disk: only IDs with a version, which never change.
fn read_ensembl_cache(path: &Path) -> Option<Transcript> {
    let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).ok()?).ok()?;
    let text = |k: &str| v[k].as_str().map(String::from);
    let t = Transcript {
        accession: text("accession")?,
        gene: text("gene")?,
        definition: text("definition")?,
        mrna: text("mrna")?.into_bytes(),
        cds_start: v["start"].as_u64()? as usize,
        cds_end: v["end"].as_u64()? as usize,
        protein: text("protein")?,
    };
    (t.cds_start < t.cds_end && t.cds_end <= t.mrna.len()).then_some(t)
}

fn cached_ensembl(id: &str, cache: &Path) -> Result<Transcript, VariantError> {
    let path = |acc: &str| cache.join(format!("{acc}.ensembl2.json"));
    if let Some(t) = id
        .contains('.')
        .then(|| read_ensembl_cache(&path(id)))
        .flatten()
    {
        return Ok(t);
    }
    let t = ensembl(id)?;
    if verify(&t, id).is_ok() && t.accession.contains('.') {
        let v = serde_json::json!({
            "accession": t.accession, "gene": t.gene, "definition": t.definition,
            "mrna": String::from_utf8_lossy(&t.mrna), "start": t.cds_start, "end": t.cds_end, "protein": t.protein,
        });
        let _ = std::fs::create_dir_all(cache);
        write_whole(&path(&t.accession), &v.to_string());
    }
    Ok(t)
}

/// Write a cache file under a temporary name first, so that a reader never sees half of it.
fn write_whole(path: &Path, text: &str) {
    let part = path.with_extension(format!("part{}", std::process::id()));
    if std::fs::write(&part, text).is_ok() && std::fs::rename(&part, path).is_err() {
        let _ = std::fs::remove_file(&part);
    }
}

/// The protein covers the whole CDS (`start..end`, stop codon included).
fn whole(protein: &str, start: usize, end: usize) -> bool {
    protein.len() * 3 + 3 >= end - start
}

pub fn get_transcript(accession: &str, cache: &Path) -> Result<Transcript, VariantError> {
    let (acc, _) = read_query(accession);
    let found = retrieve(&acc, cache)?;
    verify(&found, &acc)?;
    Ok(found)
}

fn retrieve(acc: &str, cache: &Path) -> Result<Transcript, VariantError> {
    if is_ensembl(acc) {
        return cached_ensembl(acc, cache);
    }
    if !is_accession(acc) {
        return err(format!(
            "'{acc}' is not a transcript ID that can be looked up. Type an NCBI RefSeq ID (NM_000558.5) or an Ensembl ID (ENST00000320868.9), or paste the sequence."
        ));
    }
    let gb: PathBuf = cache.join(format!("{acc}.gb"));
    let ds: PathBuf = cache.join(format!("{acc}.ds.tsv"));
    let versioned = acc.contains('.');
    if let Some(t) = versioned
        .then(|| std::fs::read_to_string(&gb).ok())
        .flatten()
        .and_then(|t| parse_genbank(&t).ok())
    {
        return Ok(t);
    }
    if let Some(t) = versioned
        .then(|| std::fs::read_to_string(&ds).ok())
        .flatten()
        .and_then(|t| read_ds_cache(acc, &t))
    {
        return Ok(t);
    }
    let _ = std::fs::create_dir_all(cache);
    // 1. NCBI E-utilities (one GenBank record, the authority: it knows selenocysteine); 2. the NCBI Datasets API,
    // started as well if the first has not answered after 1.5 s or has failed. The whole lookup ends within 25 s.
    use std::sync::mpsc;
    use std::time::{Duration, Instant};
    enum Got {
        Ds(Result<Transcript, String>),
        Gb(Result<String, VariantError>),
    }
    let (tx, rx) = mpsc::channel();
    let (a1, tx1) = (acc.to_string(), tx.clone());
    std::thread::spawn(move || {
        let _ = tx1.send(Got::Gb(download(&a1)));
    });
    let started = Instant::now();
    let mut second = Some(tx);
    let (mut ds_err, mut gb_err) = (String::new(), String::new());
    while started.elapsed() < Duration::from_secs(25) {
        if !gb_err.is_empty() || started.elapsed() > Duration::from_millis(1500) {
            if let Some(t2) = second.take() {
                let a = acc.to_string();
                std::thread::spawn(move || {
                    let _ = t2.send(Got::Ds(datasets(&a)));
                });
            }
        }
        match rx.recv_timeout(Duration::from_millis(100)) {
            Ok(Got::Gb(Ok(text))) if text.starts_with("LOCUS") => {
                // a record that cannot be used (non-coding, split CDS) is the answer
                let t = parse_genbank(&text)?;
                write_whole(&gb, &text);
                return Ok(t);
            }
            Ok(Got::Gb(Ok(_))) => gb_err = "the record could not be read".into(),
            Ok(Got::Gb(Err(VariantError(m)))) => {
                if not_found(&m) {
                    return err(format!(
                        "NCBI has no record {acc}. Check the number and the version."
                    ));
                }
                gb_err = m;
            }
            Ok(Got::Ds(Ok(t))) => {
                let line = format!(
                    "{}\t{}\t{}\t{}\n{}\n",
                    t.gene,
                    t.cds_start,
                    t.cds_end,
                    t.definition,
                    String::from_utf8_lossy(&t.mrna)
                );
                write_whole(&ds, &line);
                return Ok(t);
            }
            Ok(Got::Ds(Err(e))) => ds_err = e,
            Err(mpsc::RecvTimeoutError::Disconnected) => break,
            Err(_) => {}
        }
        if !gb_err.is_empty() && !ds_err.is_empty() {
            break;
        }
    }
    err(format!(
        "Could not get {acc} from NCBI. E-utilities: {}. Datasets API: {}. Check the internet connection or proxy, or paste the sequence instead.",
        if gb_err.is_empty() { "no answer in time" } else { &gb_err },
        if ds_err.is_empty() { "no answer in time" } else { &ds_err }
    ))
}

/// A transcript from the text of a cache file: gene, CDS start, CDS end and definition (tab-separated), then the mRNA.
pub fn read_ds_cache(acc: &str, text: &str) -> Option<Transcript> {
    if !text.ends_with('\n') {
        return None; // cut off while it was written
    }
    let mut l = text.lines();
    let h: Vec<&str> = l.next()?.splitn(4, '\t').collect();
    let mrna: Vec<u8> = l.next()?.bytes().collect();
    let (s, e) = (
        h.get(1)?.parse::<usize>().ok()?,
        h.get(2)?.parse::<usize>().ok()?,
    );
    if e > mrna.len() || s >= e {
        return None;
    }
    let protein = translate(&mrna, s).0;
    if !whole(&protein, s, e) || !protein.starts_with('M') {
        return None; // cut short at a selenocysteine by an earlier version: look it up again
    }
    Some(Transcript {
        accession: acc.to_string(),
        gene: h[0].to_string(),
        definition: h.get(3)?.to_string(),
        protein,
        mrna,
        cds_start: s,
        cds_end: e,
    })
}

/// Build a Transcript from pasted FASTA or raw text. DNA/RNA: c.1 is the A of the first ATG. Protein: p. variants only.
pub fn from_sequence(text: &str) -> Result<Transcript, VariantError> {
    let mut name = "user_sequence".to_string();
    let mut lines = text.trim().lines().map(str::trim);
    let mut body: Vec<&str> = Vec::new();
    if let Some(first) = lines.next() {
        if let Some(h) = first.strip_prefix('>') {
            if let Some(n) = h.split_whitespace().next() {
                name = n.to_string();
            }
        } else {
            body.push(first);
        }
    }
    body.extend(lines);
    let seq: Vec<u8> = body
        .concat()
        .bytes()
        .filter(|b| !b.is_ascii_whitespace() && !b.is_ascii_digit())
        .map(|b| b.to_ascii_uppercase())
        .map(|b| if b == b'U' { b'T' } else { b })
        .collect();
    if seq.len() < 10 {
        return err("The sequence is too short (at least 10 letters).");
    }
    if !seq.iter().all(|b| b.is_ascii_uppercase() || *b == b'*') {
        return err("The sequence contains characters that are not letters.");
    }
    if seq.iter().all(|b| b"ACGTN".contains(b)) {
        let Some(start) = seq.windows(3).position(|w| w == b"ATG") else {
            return err("No ATG start codon was found in the DNA sequence. Paste it starting at the start codon, or paste the protein sequence.");
        };
        let (protein, stopped) = translate(&seq, start);
        let end = start + (protein.len() + usize::from(stopped)) * 3;
        return Ok(Transcript {
            accession: name.clone(),
            gene: String::new(),
            definition: format!(
                "{name} (DNA you pasted; c.1 is the first ATG, at position {})",
                start + 1
            ),
            mrna: seq,
            cds_start: start,
            cds_end: end,
            protein,
        });
    }
    let protein: String = seq
        .iter()
        .map(|&b| b as char)
        .collect::<String>()
        .trim_end_matches('*')
        .to_string();
    Ok(Transcript {
        accession: name.clone(),
        gene: String::new(),
        definition: format!("{name} (protein you pasted; use p. variants)"),
        mrna: vec![],
        cds_start: 0,
        cds_end: 0,
        protein,
    })
}
