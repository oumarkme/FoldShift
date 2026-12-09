//! FoldShift service: every action of the page (sequences, comparisons, rotating view, history), independent of how
//! requests arrive. The desktop app passes them in through its own URL scheme, the test server over HTTP.

use psplot_core::compare::{
    align_sequences, changes_between, compare, distance_table_csv, limits, marked_rows,
    plain_summary, sequence_changes, Comparison, Options,
};
use psplot_core::structure::{load_any, transform_cif, transform_pdb, AfResult};
use psplot_core::transcript::{
    from_sequence, get_transcript, is_accession, is_ensembl, read_ds_cache, read_query,
};
use psplot_core::variants::{apply_variants, VariantError};
use psplot_render::{
    cpu_budget, encode_jpeg, figure, profile_figure, view_data, with_threads, Kind, Style,
    PREVIEW_DPI, PRINT_DPI,
};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

/// The page, embedded in the program.
pub const INDEX: &str = include_str!("../page/index.html");
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// A finished comparison kept in memory so the rotating view is quick.
type Cached = Arc<(Comparison, Params)>;

/// One request from the page. `path` starts with `/`; `query` is the text after `?`.
pub struct Request {
    pub method: String,
    pub path: String,
    pub query: String,
    pub content_type: String,
    pub body: Vec<u8>,
}

/// The answer to a request. `filename` is set for a picture made to be saved.
pub struct Response {
    pub status: u16,
    pub content_type: &'static str,
    pub body: Vec<u8>,
    pub filename: Option<&'static str>,
}

impl Response {
    fn new(status: u16, content_type: &'static str, body: Vec<u8>) -> Self {
        Response {
            status,
            content_type,
            body,
            filename: None,
        }
    }

    fn empty(status: u16) -> Self {
        Response::new(status, "text/plain", Vec::new())
    }
}

pub struct State {
    /// Runs of this session, `<home>/runs/s<pid>_<ms>`; deleted when the app quits.
    pub runs: PathBuf,
    cache: PathBuf,
    jobs: Mutex<HashMap<String, Value>>,
    busy: AtomicUsize,
    counter: AtomicUsize,
    cache_cmp: Mutex<Vec<(String, Cached)>>,
}

impl State {
    /// A new session under `home` (see `data_home`). Folders left by crashed sessions (older than 12 h) are removed;
    /// a session that is still open in another window is never touched.
    pub fn new(home: &Path) -> State {
        let sessions = home.join("runs");
        remove_old_sessions(&sessions);
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0, |d| d.as_millis());
        let st = State {
            runs: sessions.join(format!("s{}_{stamp}", std::process::id())),
            cache: home.join("cache"),
            jobs: Mutex::new(HashMap::new()),
            busy: AtomicUsize::new(0),
            counter: AtomicUsize::new(0),
            cache_cmp: Mutex::new(Vec::new()),
        };
        let _ = std::fs::create_dir_all(&st.runs);
        st
    }

    /// Number of comparisons being drawn now.
    pub fn busy(&self) -> usize {
        self.busy.load(Ordering::SeqCst)
    }

    fn dir(&self) -> PathBuf {
        self.runs.clone()
    }
}

/// The folder for runs and the transcript cache: `PSPLOT_HOME`, else the usual place for app data.
pub fn data_home() -> PathBuf {
    if let Ok(p) = std::env::var("PSPLOT_HOME") {
        return PathBuf::from(p);
    }
    let home = |v: &str| std::env::var(v).map(PathBuf::from).ok();
    if cfg!(windows) {
        home("LOCALAPPDATA")
            .or_else(|| home("USERPROFILE"))
            .unwrap_or_else(|| PathBuf::from("."))
            .join("FoldShift")
    } else if cfg!(target_os = "macos") {
        home("HOME")
            .unwrap_or_else(|| PathBuf::from("."))
            .join("Library/Application Support/FoldShift")
    } else {
        home("XDG_DATA_HOME")
            .or_else(|| home("HOME").map(|h| h.join(".local/share")))
            .unwrap_or_else(|| PathBuf::from("."))
            .join("FoldShift")
    }
}

fn json_resp(code: u16, v: Value) -> Response {
    Response::new(code, "application/json", v.to_string().into_bytes())
}

fn err(code: u16, m: &str) -> Response {
    json_resp(code, json!({ "error": m }))
}

// ---------------------------------------------------------------- multipart
struct Part {
    name: String,
    data: Vec<u8>,
}

fn find(h: &[u8], n: &[u8], from: usize) -> Option<usize> {
    h.get(from..)?
        .windows(n.len())
        .position(|w| w == n)
        .map(|p| p + from)
}

fn multipart(body: &[u8], ctype: &str) -> Vec<Part> {
    let Some(b) = ctype.split("boundary=").nth(1) else {
        return vec![];
    };
    let delim = format!("--{}", b.trim_matches('"')).into_bytes();
    let mut parts = Vec::new();
    let mut pos = find(body, &delim, 0);
    while let Some(p) = pos {
        let start = p + delim.len();
        if body.get(start..start + 2) == Some(b"--") {
            break;
        }
        let Some(hdr_end) = find(body, b"\r\n\r\n", start) else {
            break;
        };
        let headers = String::from_utf8_lossy(&body[start..hdr_end]).to_string();
        let next = find(body, &delim, hdr_end + 4).unwrap_or(body.len());
        let data_end = next.saturating_sub(2).max(hdr_end + 4);
        let name = headers
            .split("name=\"")
            .nth(1)
            .and_then(|s| s.split('"').next())
            .unwrap_or("")
            .to_string();
        parts.push(Part {
            name,
            data: body[hdr_end + 4..data_end].to_vec(),
        });
        pos = Some(next).filter(|n| *n < body.len());
    }
    parts
}

// ---------------------------------------------------------------- handlers
fn sequence(st: &State, body: &[u8]) -> Response {
    let Ok(d) = serde_json::from_slice::<Value>(body) else {
        return err(400, "Bad request.");
    };
    match sequences(&st.cache, &d) {
        Ok(v) => json_resp(200, v),
        Err(e) => json_resp(400, e),
    }
}

/// Reference and case protein of a transcript and its variants. `d` holds what the page sends: `transcript` (an
/// NM_ or ENST ID, maybe with a variant), or `sequence` (pasted DNA or protein), `variants` (one per line, or
/// separated by `,` or `;`), or `example: true`. `cache` is the transcript cache folder. An error is a JSON object
/// with `error` (and `paste: true` when the ID could not be looked up).
pub fn sequences(cache: &Path, d: &Value) -> Result<Value, Value> {
    let fail = |m: &str| json!({ "error": m });
    let s = |k: &str| d[k].as_str().unwrap_or("").to_string();
    // nothing typed at all: the page asks for the example, which needs no download
    let example = d["example"].as_bool() == Some(true);
    let own = !s("sequence").trim().is_empty();
    let tx = if example {
        read_ds_cache("NM_001122955.4", EXAMPLE_TRANSCRIPT)
            .ok_or_else(|| VariantError("The built-in example could not be read.".into()))
    } else if own {
        from_sequence(&s("sequence"))
    } else {
        get_transcript(&s("transcript"), cache)
    };
    let tx = match tx {
        Ok(t) => t,
        // an ID that cannot be looked up: the page asks for the sequence instead
        Err(e) => return Err(json!({ "error": e.0, "paste": !own })),
    };
    // a variant pasted together with the ID, as in NM_000558.5:c.179G>A
    // (kept when the user then pastes the sequence themselves)
    let pasted = (!example)
        .then(|| read_query(&s("transcript")).1)
        .flatten()
        // with a pasted sequence, plain words after the ID are not a variant
        .filter(|v| {
            !own || ["c.", "p.", ">", "del", "dup", "ins"]
                .iter()
                .any(|k| v.contains(k))
        });
    let mut variants = if example {
        "c.974dupG".to_string()
    } else {
        s("variants")
    };
    if let Some(v) = pasted {
        if variants.trim().is_empty() {
            variants = v;
        } else if variants.trim() != v {
            return Err(fail(
                "A variant is typed in the ID box and another in the variant box. Keep one.",
            ));
        }
    }
    let vs: Vec<String> = variants
        .split(['\n', ',', ';'])
        .map(|x| x.trim().to_string())
        .filter(|x| !x.is_empty())
        .collect();
    // "NM_...:c." names its transcript: positions must not be applied to another one
    if !own && !example {
        for v in &vs {
            let Some((head, _)) = v.split_once(':') else {
                continue;
            };
            let id = read_query(head).0;
            let same = if id.contains('.') {
                id == tx.accession
            } else {
                tx.accession.split('.').next() == Some(id.as_str())
            };
            if (is_accession(&id) || is_ensembl(&id)) && !same {
                return Err(fail(&format!(
                    "{v} is written for {id}, but the sequence is {}.",
                    tx.accession
                )));
            }
        }
    }
    let mut res = match apply_variants(&tx, &vs) {
        Ok(r) => r,
        Err(e) => return Err(fail(&e.0)),
    };
    if own && tx.cds_start > 0 && !tx.mrna.is_empty() {
        res.notes.push(format!(
            "c.1 was taken as the A of the first ATG, base {} of your sequence. If that is not the real start codon, the numbering is wrong: delete the bases in front of the real one.",
            tx.cds_start + 1
        ));
    }
    if tx.protein.contains('U') || res.protein.contains('U') {
        res.notes.push("This protein contains selenocysteine (U). AlphaFold Server takes the 20 standard amino acids only: replace U with C before pasting, and report that you did. Only the original TGA codons are read as U; a new TGA is read as stop.".into());
    }
    let gene = if tx.gene.is_empty() {
        tx.accession.clone()
    } else {
        tx.gene.clone()
    };
    let ref_name = format!("{gene} reference {}", tx.accession);
    let case_name = format!(
        "{gene} case {}",
        if res.variants.is_empty() {
            "no variant".to_string()
        } else {
            res.variants.join(" ")
        }
    );
    let (rs, cs) = (tx.protein.as_bytes(), res.protein.as_bytes());
    let numbers: Vec<i32> = (1..=rs.len() as i32).collect();
    let changes = changes_between(rs, cs, &align_sequences(rs, cs, true), &numbers, false)
        .unwrap_or_default();
    Ok(json!({
        "changes": changes,
        "gene": gene, "accession": tx.accession, "definition": tx.definition,
        "reference": tx.protein, "case": res.protein, "changed": res.changed, "notes": res.notes,
        "variants": res.variants, "ref_name": ref_name, "case_name": case_name
    }))
}

struct Params {
    opt: Options,
    style: Style,
    /// The form fields as received; saved as params.json.
    raw: HashMap<String, String>,
}

/// Residue numbers typed by the user (marks, zoom, alignment region) are numbers of the reference file, such as 508 for
/// Phe508. Turn them into positions 1, 2, 3, ... of the loaded reference. Numbers that are not in the file are dropped.
/// Files whose numbers repeat (several chains) keep the position meaning.
fn apply_numbering(p: &mut Params, r: &AfResult) {
    let nums = psplot_core::compare::numbering(&r.models[r.best()].resnums);
    if nums.iter().enumerate().all(|(i, &n)| n == i as i32 + 1) {
        return;
    }
    let pos: HashMap<i64, usize> = nums
        .iter()
        .enumerate()
        .map(|(i, &n)| (n as i64, i + 1))
        .collect();
    let map = |v: &[usize]| -> Vec<usize> {
        v.iter()
            .filter_map(|&n| pos.get(&(n as i64)).copied())
            .collect()
    };
    p.style.marks = map(&p.style.marks);
    p.style.focus = map(&p.style.focus);
    if !p.opt.fit_region.trim().is_empty() {
        p.opt.fit_region = map(&residue_list(&p.opt.fit_region))
            .iter()
            .map(|n| n.to_string())
            .collect::<Vec<_>>()
            .join(",");
        if p.opt.fit_region.is_empty() {
            p.opt.fit_region = "0".into(); // none of the typed residues exists: an empty selection, not "automatic"
        }
    }
}

/// "20 - 25" and "20–25" are the range "20-25", not the two residues 20 and 25.
fn join_ranges(text: &str) -> String {
    let text = text.replace(['\u{2013}', '\u{2212}'], "-");
    let parts: Vec<&str> = text.split('-').collect();
    let last = parts.len() - 1;
    parts
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let p = if i > 0 { p.trim_start() } else { p };
            if i < last {
                p.trim_end()
            } else {
                p
            }
        })
        .collect::<Vec<_>>()
        .join("-")
}

/// Between residue numbers: commas, semicolons, and any white space (also the non-breaking space of pasted text).
fn between(c: char) -> bool {
    c == ',' || c == ';' || c.is_whitespace()
}

fn residue_list(text: &str) -> Vec<usize> {
    // "12, 20-25" -> [12, 20, 21, ..., 25]
    let mut out = Vec::new();
    for part in join_ranges(text).split(between).filter(|p| !p.is_empty()) {
        let nums: Vec<usize> = part
            .split('-')
            .filter_map(|x| x.trim().parse().ok())
            .collect();
        match nums.as_slice() {
            [a] => out.push(*a),
            [a, b] if a <= b && b - a < 100_000 => out.extend(*a..=*b),
            _ => {}
        }
    }
    out
}

/// Text that `residue_list` would skip without a word (such as "c.120") is an error.
fn check_residues(label: &str, text: &str) -> Result<(), String> {
    let text = join_ranges(text);
    let bad = text.split(between).find(|p| {
        let plain = p.bytes().all(|b| b.is_ascii_digit() || b == b'-');
        !p.is_empty() && (!plain || p.starts_with('-') || residue_list(p).is_empty())
    });
    match bad {
        None => Ok(()),
        Some(p) => Err(format!(
            "{label}: \"{p}\" is not understood. Type protein residue numbers, for example 60 or 58, 87 or 20-25. \
             A c. position is not a residue number: c.120 lies in residue 40."
        )),
    }
}

fn parse_params(f: &HashMap<String, String>) -> Result<Params, String> {
    let num = |k: &str, d: f64| -> Result<f64, String> {
        match f.get(k).map(|s| s.trim()).filter(|s| !s.is_empty()) {
            None => Ok(d),
            Some(s) => s
                .parse::<f64>()
                .map_err(|_| "An option is not a number.".to_string()),
        }
    };
    let text = |k: &str| f.get(k).cloned().unwrap_or_default();
    check_residues("Mark residues", &text("mark"))?;
    check_residues("Zoom on residues", &text("focus"))?;
    check_residues("Align on residues", &text("fit_region"))?;
    let style = Style {
        cap: num("cap", 10.0)?.max(1.0),
        view: num("view", 0.0)? as u8,
        marks: residue_list(&text("mark")),
        annotate: f.get("annot").map(|v| v.trim()) != Some("0"),
        focus: residue_list(&text("focus")),
        plddt_panel: f.get("plddt").map(|v| v.trim()) != Some("0"),
        yaw: num("yaw", 0.0)? as f32,
        pitch: num("pitch", 0.0)? as f32,
        roll: num("roll", 0.0)? as f32,
        zoom: num("zoom", 1.0)? as f32,
        steady: false,
    };
    Ok(Params {
        opt: Options {
            // one spelling for the core: "20 - 25 30" becomes "20-25,30"
            fit_region: join_ranges(&text("fit_region"))
                .split(between)
                .filter(|p| !p.is_empty())
                .collect::<Vec<_>>()
                .join(","),
            min_plddt: num("min_plddt", 70.0)?,
            cutoff: num("cutoff", 2.0)?,
            robustness: true,
            blosum: f.get("pairing").map(|v| v.trim()) != Some("identity"),
        },
        style,
        raw: f.clone(),
    })
}

fn write(dir: &Path, name: &str, data: &[u8]) -> Result<(), String> {
    std::fs::write(dir.join(name), data).map_err(|e| format!("Could not write {name}: {e}"))
}

/// Load the saved upload of one side ("ref" or "case"): `<side>.zip` holds the structure file or zip
/// (whatever its type), `<side>.name` its original name, `<side>.pae` an optional PAE file.
fn load_side(dir: &Path, side: &str, label: &str) -> Result<AfResult, String> {
    let bytes = std::fs::read(dir.join(format!("{side}.zip")))
        .map_err(|e| format!("Could not open the {label} file: {e}"))?;
    let name = std::fs::read_to_string(dir.join(format!("{side}.name"))).unwrap_or_default();
    let pae = std::fs::read(dir.join(format!("{side}.pae"))).ok();
    load_any(&bytes, &name, pae.as_deref()).map_err(|e| format!("{label} file: {e}"))
}

/// Read one side and keep the chosen chains.
fn load_one(dir: &Path, side: &str, label: &str, chains: &str) -> Result<AfResult, String> {
    let mut a = load_side(dir, side, label)?;
    a.keep_chains(chains)
        .map_err(|e| format!("{label} file: {e}"))?;
    Ok(a)
}

/// Run `a` and `b` at the same time when the thread budget allows two threads, else one after the other.
fn both<A: Send, B>(
    a: impl FnOnce() -> Result<A, String> + Send,
    b: impl FnOnce() -> Result<B, String>,
) -> Result<(A, B), String> {
    if cpu_budget() < 2 {
        return Ok((a()?, b()?));
    }
    std::thread::scope(|sc| {
        let ha = sc.spawn(a);
        let rb = b();
        let ra = ha
            .join()
            .unwrap_or_else(|_| Err("Internal error while reading the file.".into()));
        Ok((ra?, rb?))
    })
}

/// Read the reference and the case.
fn load_pair(dir: &Path, chains: &str) -> Result<(AfResult, AfResult), String> {
    both(
        || load_one(dir, "ref", "Reference", chains),
        || load_one(dir, "case", "Case", chains),
    )
}

/// Compared when the user chooses no file: BSCL2 (NM_001122955.4) and c.974dupG, p.(Ile326HisfsTer12), reduced
/// AlphaFold Server results (see crates/service/assets/README.md).
const EXAMPLE_REFERENCE: &[u8] = include_bytes!("../assets/demo-bscl2_reference.zip");
const EXAMPLE_CASE: &[u8] = include_bytes!("../assets/demo-bscl2_case.zip");

/// The transcript of the example, for the Sequences step (NCBI RefSeq NM_001122955.4).
const EXAMPLE_TRANSCRIPT: &str = include_str!("../assets/demo-bscl2_transcript.tsv");

const SIDE_FILES: [&str; 6] = [
    "ref.zip",
    "ref.name",
    "ref.pae",
    "case.zip",
    "case.name",
    "case.pae",
];

fn run_job(st: &State, id: &str, dir: &Path, p: Params) -> Result<Value, String> {
    let (r, c) = load_pair(dir, p.raw.get("chains").map_or("", |s| s.as_str()))?;
    let (cmp, p, summary) = analyze(dir, &r, &c, p)?;
    remember(st, id, cmp, p);
    Ok(summary)
}

/// One input structure for `compare_files`: the file (zip, mmCIF or PDB), its name, and an optional PAE file.
pub struct Input {
    pub data: Vec<u8>,
    pub name: String,
    pub pae: Option<Vec<u8>>,
}

/// Compare two structures and write every output of a run into `dir` (figures, tables, aligned model,
/// `summary.json`, `summary.txt`, `params.json`). `fields` are the page's form fields (`chains`, `mark`, `focus`,
/// `fit_region`, `min_plddt`, `cutoff`, `cap`, `pairing`, `view`, `annot`, `plddt`, `yaw`, `pitch`, `roll`, `zoom`,
/// `ref_name`, `case_name`); missing ones take their defaults. Returns the summary.
pub fn compare_files(
    dir: &Path,
    reference: &Input,
    case: &Input,
    fields: &HashMap<String, String>,
) -> Result<Value, String> {
    let p = parse_params(fields)?;
    let chains = fields.get("chains").map_or("", |s| s.as_str());
    let load = |i: &Input, label: &str| -> Result<AfResult, String> {
        let mut a = load_any(&i.data, &i.name, i.pae.as_deref())
            .map_err(|e| format!("{label} file: {e}"))?;
        a.keep_chains(chains)
            .map_err(|e| format!("{label} file: {e}"))?;
        Ok(a)
    };
    let (r, c) = both(|| load(reference, "Reference"), || load(case, "Case"))?;
    std::fs::create_dir_all(dir).map_err(|e| format!("Could not create {}: {e}", dir.display()))?;
    Ok(analyze(dir, &r, &c, p)?.2)
}

/// Compare loaded structures and write the outputs into `dir`.
fn analyze(
    dir: &Path,
    r: &AfResult,
    c: &AfResult,
    mut p: Params,
) -> Result<(Comparison, Params, Value), String> {
    apply_numbering(&mut p, r);
    let cmp = compare(r, c, &p.opt)?;
    outputs(dir, &cmp, &p)?;
    let mut raw = p.raw.clone();
    raw.remove("from_job");
    raw.remove("ref_from");
    write(
        dir,
        "params.json",
        serde_json::to_string(&raw).unwrap().as_bytes(),
    )?;
    let plain = plain_summary(&cmp);
    // the table lists the typed residues and the changed ones (a long change by its first and last residue)
    let changes = sequence_changes(&cmp);
    let mut rows = p.style.marks.clone();
    for ch in &changes {
        let v = &ch.ref_res;
        if v.len() <= 10 {
            rows.extend(v.iter().map(|i| i + 1));
        } else {
            rows.extend([v[0] + 1, v[v.len() - 1] + 1]);
        }
    }
    rows.sort_unstable();
    rows.dedup();
    write(dir, "summary.txt", plain.join("\n").as_bytes())?;
    let summary = json!({
        "stats": cmp.stats, "blocks": cmp.blocks, "robustness": cmp.robustness,
        "missing_in_case": cmp.missing_in_case.iter().map(|&(a, b)| (cmp.ref_num[a - 1], cmp.ref_num[b - 1])).collect::<Vec<_>>(), "extra_in_case": cmp.extra_in_case.iter().map(|&(a, b)| (cmp.case_num[a - 1], cmp.case_num[b - 1])).collect::<Vec<_>>(), "plain": plain,
        "ss_changes": cmp.ss_changes, "marked": marked_rows(&cmp, &rows), "changes": changes, "limits": limits(&cmp),
        "reference": cmp.ref_name, "case": cmp.case_name, "version": VERSION,
        "has_plddt": p.style.plddt_panel && cmp.ref_model.has_conf && cmp.case_model.has_conf,
        "has_pae": cmp.ref_model.pae.is_some() && cmp.case_model.pae.is_some(),
        "sources": [cmp.ref_source, cmp.case_source]
    });
    write(
        dir,
        "summary.json",
        serde_json::to_string_pretty(&summary).unwrap().as_bytes(),
    )?;
    Ok((cmp, p, summary))
}

fn remember(st: &State, id: &str, cmp: Comparison, p: Params) {
    let mut c = st.cache_cmp.lock().unwrap();
    c.retain(|(k, _)| k != id);
    c.push((id.to_string(), Arc::new((cmp, p))));
    while c.len() > 4 {
        c.remove(0);
    }
}

/// The comparison of a run: from memory, or rebuilt from the stored zips and parameters.
fn comparison_of(st: &State, id: &str) -> Result<Cached, String> {
    if let Some((_, v)) = st.cache_cmp.lock().unwrap().iter().find(|(k, _)| k == id) {
        return Ok(Arc::clone(v));
    }
    if !valid_id(id) {
        return Err("Unknown run.".into());
    }
    let dir = st.dir().join(id);
    let raw: HashMap<String, String> = std::fs::read_to_string(dir.join("params.json"))
        .ok()
        .and_then(|t| serde_json::from_str(&t).ok())
        .ok_or("This run is no longer available.")?;
    let mut p = parse_params(&raw)?;
    let (r, c) = load_pair(&dir, p.raw.get("chains").map_or("", |s| s.as_str()))?;
    apply_numbering(&mut p, &r);
    let cmp = compare(&r, &c, &p.opt)?;
    let v = Arc::new((cmp, p));
    let mut cc = st.cache_cmp.lock().unwrap();
    cc.push((id.to_string(), Arc::clone(&v)));
    while cc.len() > 4 {
        cc.remove(0);
    }
    Ok(v)
}

fn query_param(q: &str, key: &str) -> Option<String> {
    q.split('&')
        .filter_map(|kv| kv.split_once('='))
        .find(|(k, _)| *k == key)
        .map(|(_, v)| v.to_string())
}

/// A picture of a finished run from any angle:
/// `/api/view?job=..&kind=overlay|distance|plddt&yaw=..&pitch=..&roll=..&zoom=..`. The viewer gets a square frame of
/// fixed size; with `dl` the picture is cropped like the other figures.
fn view_response(st: &State, q: &str) -> Response {
    let id = query_param(q, "job").unwrap_or_default();
    let cp = match comparison_of(st, &id) {
        Ok(v) => v,
        Err(e) => return err(404, &e),
    };
    let f = |k: &str, d: f32| {
        query_param(q, k)
            .and_then(|v| v.parse::<f32>().ok())
            .unwrap_or(d)
    };
    let mut style = cp.1.style.clone();
    style.yaw = f("yaw", style.yaw);
    style.pitch = f("pitch", style.pitch);
    style.roll = f("roll", style.roll);
    style.zoom = f("zoom", style.zoom);
    style.steady = query_param(q, "dl").is_none();
    let kind = match query_param(q, "kind").as_deref() {
        Some("distance") => Kind::Distance,
        Some("plddt") => Kind::Plddt,
        _ => Kind::Overlay,
    };
    let dpi = if query_param(q, "dl").is_some() {
        PRINT_DPI
    } else if query_param(q, "fast").is_some() {
        PREVIEW_DPI / 3.0
    } else {
        PREVIEW_DPI
    };
    let img = {
        let _drawing = DRAWING.lock().unwrap_or_else(|e| e.into_inner());
        figure(&cp.0, kind, &style, dpi)
    };
    let mut r = Response::new(200, "image/jpeg", encode_jpeg(&img, dpi));
    if query_param(q, "dl").is_some() {
        r.filename = Some(match kind {
            Kind::Overlay => "overlay_this_view.jpeg",
            Kind::Distance => "distance_map_this_view.jpeg",
            Kind::Plddt => "confidence_map_this_view.jpeg",
        });
    }
    r
}

/// Coordinates, colors and the camera of a run, for the page's own fast rotation.
fn viewdata_response(st: &State, q: &str) -> Response {
    let id = query_param(q, "job").unwrap_or_default();
    let cp = match comparison_of(st, &id) {
        Ok(v) => v,
        Err(e) => return err(404, &e),
    };
    let kind = match query_param(q, "kind").as_deref() {
        Some("distance") => Kind::Distance,
        Some("plddt") => Kind::Plddt,
        _ => Kind::Overlay,
    };
    let d = view_data(&cp.0, kind, &cp.1.style);
    let r1 = |x: f32| (x * 100.0).round() / 100.0;
    let chains: Vec<Value> = d
        .chains
        .iter()
        .map(|c| {
            json!({
                "ca": c.ca.iter().flat_map(|p| [r1(p[0]), r1(p[1]), r1(p[2])]).collect::<Vec<_>>(),
                "col": c.col.iter().map(|k| format!("#{:02x}{:02x}{:02x}", k[0], k[1], k[2])).collect::<Vec<_>>(),
                "alpha": c.alpha, "breaks": c.breaks,
            })
        })
        .collect();
    let body = json!({"axes": d.axes, "center": d.center, "half": d.half, "chains": chains});
    json_resp(200, body)
}

/// Earlier runs, newest first, for the History list.
fn history(st: &State) -> Value {
    let mut rows: Vec<(SystemTime, Value)> = Vec::new();
    if let Ok(rd) = std::fs::read_dir(st.dir()) {
        for e in rd.flatten() {
            let id = e.file_name().to_string_lossy().to_string();
            if !valid_id(&id) {
                continue;
            }
            let p = e.path();
            let Some(sj) = std::fs::read_to_string(p.join("summary.json"))
                .ok()
                .and_then(|t| serde_json::from_str::<Value>(&t).ok())
            else {
                continue;
            };
            let t = std::fs::metadata(p.join("summary.json"))
                .and_then(|m| m.modified())
                .unwrap_or(UNIX_EPOCH);
            rows.push((
                t,
                json!({
                    "id": id, "reference": sj["reference"], "case": sj["case"],
                    "rmsd_all": sj["stats"]["rmsd_all_aligned"], "rmsd_limit": sj["limits"]["rmsd"], "rmsd_noise": sj["limits"]["model_noise_rmsd"], "lddt": sj["stats"]["lddt_ca"],
                    "time": t.duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0),
                }),
            ));
        }
    }
    rows.sort_by_key(|r| std::cmp::Reverse(r.0));
    Value::Array(rows.into_iter().take(50).map(|r| r.1).collect())
}

/// One drawing at a time in the whole program (a comparison's figures, or a rotated view), so that FoldShift never
/// uses more than `cpu_budget()` threads.
static DRAWING: Mutex<()> = Mutex::new(());

fn outputs(dir: &Path, c: &Comparison, p: &Params) -> Result<(), String> {
    // one stand-alone 88 mm JPEG per figure at PRINT_DPI. Figures are drawn side by side and share the thread
    // budget (a frame needs about 100 MB while it is drawn).
    let mut names = vec!["overlay", "distance_map"];
    if p.style.plddt_panel && c.ref_model.has_conf && c.case_model.has_conf {
        names.push("confidence_map");
    }
    names.push("distance_profile");
    let draw = |n: &str| {
        let img = match n {
            "overlay" => figure(c, Kind::Overlay, &p.style, PRINT_DPI),
            "distance_map" => figure(c, Kind::Distance, &p.style, PRINT_DPI),
            "confidence_map" => figure(c, Kind::Plddt, &p.style, PRINT_DPI),
            _ => profile_figure(c, &p.style, PRINT_DPI),
        };
        write(dir, &format!("{n}.jpeg"), &encode_jpeg(&img, PRINT_DPI))
    };
    let budget = cpu_budget();
    let side_by_side = names.len().min(budget);
    let each = (budget / side_by_side).max(1);
    let queue = Mutex::new(names.into_iter());
    let _drawing = DRAWING.lock().unwrap_or_else(|e| e.into_inner());
    let results: Vec<Result<(), String>> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..side_by_side)
            .map(|_| {
                sc.spawn(|| {
                    with_threads(each, || loop {
                        let next = queue.lock().unwrap().next();
                        match next {
                            Some(n) => draw(n)?,
                            None => return Ok(()),
                        }
                    })
                })
            })
            .collect();
        hs.into_iter()
            .map(|h| {
                h.join()
                    .unwrap_or_else(|_| Err("Internal error while drawing the figure.".into()))
            })
            .collect()
    });
    results.into_iter().collect::<Result<(), String>>()?;
    write(
        dir,
        "residue_distances.csv",
        distance_table_csv(c).as_bytes(),
    )?;
    let mut rob =
        String::from("comparison,rmsd_all_aligned,fit_rmsd,median_distance,max_distance\n");
    for r in &c.robustness {
        rob.push_str(&format!(
            "{},{:.2},{:.2},{:.2},{:.2}\n",
            r.comparison, r.rmsd_all_aligned, r.fit_rmsd, r.median_distance, r.max_distance
        ));
    }
    write(dir, "model_robustness.csv", rob.as_bytes())?;
    write(
        dir,
        if c.case_model.pdb {
            "case_aligned_to_reference.pdb"
        } else {
            "case_aligned_to_reference.cif"
        },
        if c.case_model.pdb {
            transform_pdb(&c.case_model.cif, &c.r, &c.t)
        } else {
            transform_cif(&c.case_model.cif, &c.r, &c.t)
        }
        .as_bytes(),
    )
}

fn valid_id(s: &str) -> bool {
    s.len() == 10 && s.bytes().all(|b| b.is_ascii_hexdigit())
}

fn save_side(
    dir: &Path,
    side: &str,
    data: &[u8],
    files: &HashMap<String, Vec<u8>>,
    fields: &HashMap<String, String>,
) -> Result<(), String> {
    write(dir, &format!("{side}.zip"), data)?;
    write(
        dir,
        &format!("{side}.name"),
        fields
            .get(&format!("{side}_name"))
            .map_or("", |s| s.as_str())
            .as_bytes(),
    )?;
    match files.get(&format!("{side}_pae")).filter(|b| !b.is_empty()) {
        Some(b) => write(dir, &format!("{side}.pae"), b),
        None => Ok(()),
    }
}

fn compare_start(st: &Arc<State>, body: &[u8], ctype: &str) -> Response {
    let parts = multipart(body, ctype);
    let mut fields: HashMap<String, String> = HashMap::new();
    let mut files: HashMap<String, Vec<u8>> = HashMap::new();
    for p in parts {
        if ["ref_zip", "case_zip", "ref_pae", "case_pae"].contains(&p.name.as_str()) {
            files.insert(p.name, p.data);
        } else {
            fields.insert(p.name, String::from_utf8_lossy(&p.data).to_string());
        }
    }
    let params = match parse_params(&fields) {
        Ok(p) => p,
        Err(e) => return err(400, &e),
    };
    let n = st.counter.fetch_add(1, Ordering::SeqCst);
    let stamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let id = format!(
        "{:010x}",
        (stamp as u64 ^ (n as u64).wrapping_mul(0x9E37_79B9)) & 0xFF_FFFF_FFFF
    );
    let dir = st.dir().join(&id);
    if let Err(e) = std::fs::create_dir_all(&dir) {
        return err(500, &format!("Could not create the output folder: {e}"));
    }
    match fields.get("from_job").filter(|s| !s.is_empty()) {
        Some(prev) => {
            if !valid_id(prev) || !st.dir().join(prev).join("ref.zip").exists() {
                return err(
                    400,
                    "The earlier run is no longer available. Upload the files again.",
                );
            }
            for f in SIDE_FILES {
                let src = st.dir().join(prev).join(f);
                if src.exists() {
                    if let Err(e) = std::fs::copy(src, dir.join(f)) {
                        return err(500, &e.to_string());
                    }
                }
            }
        }
        None if fields.get("ref_from").is_some_and(|s| !s.is_empty()) => {
            let prev = fields.get("ref_from").unwrap();
            if !valid_id(prev) || !st.dir().join(prev).join("ref.zip").exists() {
                return err(
                    400,
                    "The earlier run is no longer available. Upload the files again.",
                );
            }
            let Some(c) = files.get("case_zip").filter(|c| !c.is_empty()) else {
                return err(400, "Choose the case file.");
            };
            for f in ["ref.zip", "ref.name", "ref.pae"] {
                let src = st.dir().join(prev).join(f);
                if src.exists() && std::fs::copy(src, dir.join(f)).is_err() {
                    return err(500, "Could not save the uploaded files.");
                }
            }
            if let Err(e) = save_side(&dir, "case", c, &files, &fields) {
                return err(500, &e);
            }
        }
        None if fields.get("example").is_some_and(|s| s == "1") => {
            for (side, data, name) in [
                ("ref", EXAMPLE_REFERENCE, "BSCL2_reference.zip"),
                ("case", EXAMPLE_CASE, "BSCL2_c.974dupG.zip"),
            ] {
                let named = HashMap::from([(format!("{side}_name"), name.to_string())]);
                if let Err(e) = save_side(&dir, side, data, &HashMap::new(), &named) {
                    return err(500, &e);
                }
            }
        }
        None => {
            let (Some(r), Some(c)) = (files.get("ref_zip"), files.get("case_zip")) else {
                return err(400, "Choose both files.");
            };
            if r.is_empty() || c.is_empty() {
                return err(400, "Choose both files.");
            }
            if let Err(e) = save_side(&dir, "ref", r, &files, &fields)
                .and(save_side(&dir, "case", c, &files, &fields))
            {
                return err(500, &e);
            }
        }
    }
    st.jobs
        .lock()
        .unwrap()
        .insert(id.clone(), json!({ "status": "running" }));
    st.busy.fetch_add(1, Ordering::SeqCst);
    let (st2, id2) = (Arc::clone(st), id.clone());
    std::thread::spawn(move || {
        let id3 = id2.clone();
        let st3 = Arc::clone(&st2);
        let res = std::panic::catch_unwind(move || run_job(&st3, &id3, &dir, params))
            .unwrap_or_else(|_| Err("Internal error while drawing the figure.".into()));
        let v = match res {
            Ok(s) => json!({ "status": "done", "summary": s }),
            Err(e) => json!({ "status": "error", "error": e }),
        };
        st2.jobs.lock().unwrap().insert(id2, v);
        st2.busy.fetch_sub(1, Ordering::SeqCst);
    });
    json_resp(200, json!({ "job": id }))
}

fn mime(name: &str) -> &'static str {
    match name.rsplit('.').next() {
        Some("png") => "image/png",
        Some("jpeg") | Some("jpg") => "image/jpeg",
        Some("csv") => "text/csv; charset=utf-8",
        Some("json") => "application/json",
        Some("zip") => "application/zip",
        Some("txt") => "text/plain; charset=utf-8",
        _ => "application/octet-stream",
    }
}

/// Forget everything of this session: the saved runs (history), the finished jobs and the cached comparisons.
/// The transcript cache stays (it only saves a download). Refused while a comparison is running.
fn reset(st: &State) -> Response {
    if st.busy.load(Ordering::SeqCst) > 0 {
        return err(
            409,
            "A comparison is still running. Wait for it to finish, then reset.",
        );
    }
    let dir = st.dir();
    let ids: Vec<String> = std::fs::read_dir(&dir)
        .map(|rd| {
            rd.flatten()
                .map(|e| e.file_name().to_string_lossy().to_string())
                .filter(|n| valid_id(n))
                .collect()
        })
        .unwrap_or_default();
    if let Ok(rd) = std::fs::read_dir(&dir) {
        for e in rd.flatten() {
            let _ = if e.path().is_dir() {
                std::fs::remove_dir_all(e.path())
            } else {
                std::fs::remove_file(e.path())
            };
        }
    }
    st.jobs.lock().unwrap().retain(|k, _| !ids.contains(k));
    st.cache_cmp
        .lock()
        .unwrap()
        .retain(|(k, _)| !ids.contains(k));
    json_resp(200, json!({ "cleared": ids.len() }))
}

/// Delete this session's comparisons (history) when the app quits.
pub fn remove_session(st: &State) {
    if st
        .runs
        .file_name()
        .is_some_and(|n| n.to_string_lossy().starts_with('s'))
    {
        let _ = std::fs::remove_dir_all(&st.runs);
    }
}

/// Remove session folders of earlier crashed sessions (older than 12 h).
fn remove_old_sessions(dir: &Path) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for e in rd.flatten() {
        let old = e
            .metadata()
            .and_then(|m| m.modified())
            .ok()
            .and_then(|t| t.elapsed().ok())
            .is_some_and(|d| d > Duration::from_secs(12 * 3600));
        if old && e.path().is_dir() {
            let _ = std::fs::remove_dir_all(e.path());
        }
    }
}

/// Answer one request of the page.
pub fn handle(st: &Arc<State>, req: Request) -> Response {
    let (method, url, query) = (req.method.as_str(), req.path.as_str(), req.query.as_str());
    let mut resp = match (method, url) {
        ("GET", "/") => Response::new(200, "text/html; charset=utf-8", INDEX.as_bytes().to_vec()),
        ("GET", "/api/version") => json_resp(200, json!({ "version": VERSION })),
        ("POST", "/api/reset") => reset(st),
        ("GET", "/api/history") => json_resp(200, history(st)),
        ("GET", "/api/viewdata") => viewdata_response(st, query),
        ("GET", "/api/view") => view_response(st, query),
        ("POST", "/api/sequence") => sequence(st, &req.body),
        ("POST", "/api/compare") => compare_start(st, &req.body, &req.content_type),
        ("GET", u) if u.starts_with("/api/job/") => job(st, &u["/api/job/".len()..]),
        ("GET", u) if u.starts_with("/runs/") => run_file(st, &u["/runs/".len()..]),
        _ => Response::empty(404),
    };
    if resp.status == 404 && resp.body.is_empty() {
        resp.content_type = "text/plain";
    }
    resp
}

/// State of a job: running or failed (from memory), or finished (from its folder, which also holds the options the
/// page restores).
fn job(st: &State, id: &str) -> Response {
    let mine = valid_id(id) && st.dir().join(id).is_dir();
    let mem = if mine {
        st.jobs.lock().unwrap().get(id).cloned()
    } else {
        None
    };
    let disk = || {
        let sj = std::fs::read_to_string(st.dir().join(id).join("summary.json")).ok()?;
        let p = std::fs::read_to_string(st.dir().join(id).join("params.json")).unwrap_or_default();
        Some(
            json!({ "status": "done", "summary": serde_json::from_str::<Value>(&sj).ok()?,
            "params": serde_json::from_str::<Value>(&p).unwrap_or(Value::Null) }),
        )
    };
    let unfinished = mem.filter(|v| v["status"] != "done");
    match unfinished.or_else(|| if mine { disk() } else { None }) {
        Some(v) => json_resp(200, v),
        None => err(404, "Unknown job."),
    }
}

/// A file of a run, `<id>/<name>`.
fn run_file(st: &State, rest: &str) -> Response {
    let (id, name) = rest.split_once('/').unwrap_or(("", ""));
    // plain file names only: no folders, no "..", and no drive letter (on Windows `join("C:x")` leaves the folder)
    let plain = name
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b));
    if !valid_id(id) || name.is_empty() || !plain || name.starts_with('.') {
        return Response::empty(404);
    }
    match std::fs::read(st.dir().join(id).join(name)) {
        Ok(d) => Response::new(200, mime(name), d),
        Err(_) => Response::empty(404),
    }
}

/// A file the page asks to save: `{"url": "runs/<id>/overlay.jpeg", "name": "overlay.jpeg"}` (any GET address of
/// the page) or `{"name": "settings.json", "text": "..."}`. Returns the suggested file name and the bytes.
pub fn save_request(st: &Arc<State>, body: &[u8]) -> Result<(String, Vec<u8>), String> {
    let d: Value = serde_json::from_slice(body).map_err(|_| "Bad request.".to_string())?;
    let name = d["name"].as_str().unwrap_or("");
    if let Some(t) = d["text"].as_str() {
        return Ok((name.to_string(), t.as_bytes().to_vec()));
    }
    let url = d["url"]
        .as_str()
        .ok_or("Bad request.")?
        .trim_start_matches('/');
    let (path, query) = url.split_once('?').unwrap_or((url, ""));
    let r = handle(
        st,
        Request {
            method: "GET".into(),
            path: format!("/{path}"),
            query: query.into(),
            content_type: String::new(),
            body: Vec::new(),
        },
    );
    if r.status != 200 {
        return Err("This file is no longer available.".into());
    }
    let name = r
        .filename
        .map(str::to_string)
        .unwrap_or_else(|| name.to_string());
    Ok((name, r.body))
}

/// The built-in example (BSCL2 reference and c.974dupG case) as inputs for `compare_files`.
pub fn example_inputs() -> (Input, Input) {
    let one = |data: &[u8], name: &str| Input {
        data: data.to_vec(),
        name: name.into(),
        pae: None,
    };
    (
        one(EXAMPLE_REFERENCE, "BSCL2_reference.zip"),
        one(EXAMPLE_CASE, "BSCL2_c.974dupG.zip"),
    )
}
