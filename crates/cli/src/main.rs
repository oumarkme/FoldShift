//! FoldShift on the command line (the Linux program; it also builds on Windows and macOS). Gives the same results as
//! the desktop app: both call `psplot_service`.

use psplot_service::{compare_files, data_home, example_inputs, sequences, Input, VERSION};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

const HELP: &str = "\
FoldShift: see what a variant does to a predicted protein structure.

Usage:
  foldshift sequence ID [--variant V]... [--out FILE]
  foldshift sequence --sequence FILE [--variant V]... [--out FILE]
  foldshift sequence --example [--out FILE]
      Reference and case protein for AlphaFold Server, as FASTA (to FILE, or the screen).
      ID is an NCBI NM_ or Ensembl ENST ID with its version, optionally with a variant
      (NM_000558.5:c.179G>A). V is an HGVS c. or p. variant; repeat --variant for several.
      Quote anything with > in it ('c.179G>A'), or the shell reads > as a redirection.
      FILE for --sequence holds DNA (from the ATG) or protein, FASTA or plain.
      Add --json for every detail as JSON.

  foldshift compare REFERENCE CASE --out DIR [options]
  foldshift compare --example --out DIR [options]
      Compare two structures (AlphaFold Server zip, mmCIF, or PDB) and write the figures
      (JPEG, 88 mm, 300 dpi), tables (CSV), aligned case model and summary into DIR
      (a new or empty folder).
      Options:
        --ref-pae FILE, --case-pae FILE   PAE file (JSON, npy, npz) for a plain structure file
        --chains A,B                      chains to compare (default: all)
        --mark 60,87                      residues to mark (numbers of the reference file)
        --focus 40-80                     zoom the figures on these residues
        --fit-region 1-50                 align on these residues (default: automatic)
        --min-plddt 70                    confidence below which residues are gray
        --cutoff 2                        distance (A) counted as moved
        --cap 10                          top of the distance color scale (A)
        --pairing blosum|identity         sequence alignment scoring (default blosum)
        --view N                          view preset of the page (0 = automatic)
        --yaw D, --pitch D, --roll D      turn the view (degrees)
        --zoom F                          zoom (1 = whole structure)
        --no-annotate                     do not label sequence changes
        --no-plddt                        no confidence map

  foldshift --version | --help

Transcripts are looked up at NCBI or Ensembl and cached in the FoldShift data folder
(PSPLOT_HOME, default ~/.local/share/FoldShift).
";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let help = args.iter().any(|a| a == "--help" || a == "-h");
    let res = match args.first().map(String::as_str) {
        _ if help => {
            print!("{HELP}");
            return ExitCode::SUCCESS;
        }
        None | Some("help") => {
            print!("{HELP}");
            return ExitCode::SUCCESS;
        }
        Some("--version" | "-V") => {
            println!("FoldShift {VERSION}");
            return ExitCode::SUCCESS;
        }
        Some("sequence") => Args::parse(&args[1..]).and_then(|a| sequence(&a)),
        Some("compare") => Args::parse(&args[1..]).and_then(|a| compare(&a)),
        Some(other) => Err(Error::Usage(format!("unknown command \"{other}\""))),
    };
    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(Error::Usage(m)) => {
            eprintln!("foldshift: {m}\nRun foldshift --help for the usage.");
            ExitCode::from(2)
        }
        Err(Error::Failed(m)) => {
            eprintln!("foldshift: {m}");
            ExitCode::FAILURE
        }
    }
}

enum Error {
    /// Wrong command line (exit code 2).
    Usage(String),
    /// The work itself failed (exit code 1).
    Failed(String),
}

/// Command line after the command word: options with their values, repeated `--variant`, flags, and positionals.
struct Args {
    opts: HashMap<String, String>,
    variants: Vec<String>,
    flags: Vec<String>,
    files: Vec<String>,
}

const FLAGS: [&str; 4] = ["--example", "--json", "--no-annotate", "--no-plddt"];
const OPTS: [&str; 18] = [
    "--out",
    "--sequence",
    "--variant",
    "--ref-pae",
    "--case-pae",
    "--chains",
    "--mark",
    "--focus",
    "--fit-region",
    "--min-plddt",
    "--cutoff",
    "--cap",
    "--pairing",
    "--view",
    "--yaw",
    "--pitch",
    "--roll",
    "--zoom",
];

impl Args {
    fn parse(a: &[String]) -> Result<Args, Error> {
        let mut r = Args {
            opts: HashMap::new(),
            variants: Vec::new(),
            flags: Vec::new(),
            files: Vec::new(),
        };
        let mut i = 0;
        while i < a.len() {
            let (k, inline) = match a[i].split_once('=') {
                Some((k, v)) if k.starts_with("--") => (k.to_string(), Some(v.to_string())),
                _ => (a[i].clone(), None),
            };
            if FLAGS.contains(&k.as_str()) && inline.is_none() {
                r.flags.push(k);
            } else if OPTS.contains(&k.as_str()) {
                let v = match inline {
                    Some(v) => v,
                    None => {
                        i += 1;
                        a.get(i)
                            .cloned()
                            .ok_or_else(|| Error::Usage(format!("{k} needs a value")))?
                    }
                };
                if k == "--variant" {
                    r.variants.push(v);
                } else if r.opts.insert(k.clone(), v).is_some() {
                    return Err(Error::Usage(format!("{k} is given twice")));
                }
            } else if k.starts_with("--") {
                return Err(Error::Usage(format!("unknown option {k}")));
            } else {
                r.files.push(a[i].clone());
            }
            i += 1;
        }
        Ok(r)
    }

    fn flag(&self, f: &str) -> bool {
        self.flags.iter().any(|x| x == f)
    }

    fn opt(&self, k: &str) -> Option<&str> {
        self.opts.get(k).map(String::as_str)
    }

    /// Refuse options that the command does not use, so that a typo is not silently ignored.
    fn only(&self, opts: &[&str], flags: &[&str]) -> Result<(), Error> {
        if let Some(k) = self.opts.keys().find(|k| !opts.contains(&k.as_str())) {
            return Err(Error::Usage(format!("{k} is not used by this command")));
        }
        if !self.variants.is_empty() && !opts.contains(&"--variant") {
            return Err(Error::Usage("--variant is not used by this command".into()));
        }
        match self.flags.iter().find(|f| !flags.contains(&f.as_str())) {
            Some(f) => Err(Error::Usage(format!("{f} is not used by this command"))),
            None => Ok(()),
        }
    }
}

fn read(path: &str) -> Result<Vec<u8>, Error> {
    std::fs::read(path).map_err(|e| Error::Failed(format!("cannot read {path}: {e}")))
}

fn sequence(a: &Args) -> Result<(), Error> {
    a.only(
        &["--out", "--sequence", "--variant"],
        &["--example", "--json"],
    )?;
    let mut req = json!({ "variants": a.variants.join("\n") });
    match (a.files.as_slice(), a.opt("--sequence"), a.flag("--example")) {
        ([id], None, false) => req["transcript"] = json!(id),
        ([], Some(f), false) => {
            let text = String::from_utf8_lossy(&read(f)?).to_string();
            req["sequence"] = json!(text);
        }
        ([], None, true) if a.variants.is_empty() => req["example"] = json!(true),
        ([], None, true) => return Err(Error::Usage("--example takes no --variant".into())),
        _ => {
            return Err(Error::Usage(
                "give one transcript ID, or --sequence FILE, or --example".into(),
            ))
        }
    }
    let v = sequences(&data_home().join("cache"), &req).map_err(|e| {
        let mut m = e["error"].as_str().unwrap_or("failed").to_string();
        if e["paste"] == true {
            m.push_str(" Save the transcript sequence in a file and use --sequence FILE.");
        }
        Error::Failed(m)
    })?;
    let text = if a.flag("--json") {
        serde_json::to_string_pretty(&v).unwrap() + "\n"
    } else {
        fasta(&v)
    };
    match a.opt("--out") {
        Some(p) => {
            std::fs::write(p, &text).map_err(|e| Error::Failed(format!("cannot write {p}: {e}")))?
        }
        None => print!("{text}"),
    }
    if !a.flag("--json") {
        report_sequences(&v);
    }
    Ok(())
}

/// Reference and case protein as FASTA, 60 residues a line.
fn fasta(v: &Value) -> String {
    let mut out = String::new();
    for (name, seq) in [("ref_name", "reference"), ("case_name", "case")] {
        out.push_str(&format!(">{}\n", v[name].as_str().unwrap_or(seq)));
        let s = v[seq].as_str().unwrap_or("");
        for line in s.as_bytes().chunks(60) {
            out.push_str(&String::from_utf8_lossy(line));
            out.push('\n');
        }
    }
    out
}

/// Changes and notes go to standard error, so that the FASTA can be piped.
fn report_sequences(v: &Value) {
    if let Some(d) = v["definition"].as_str().filter(|d| !d.is_empty()) {
        eprintln!("{}: {d}", v["accession"].as_str().unwrap_or(""));
    }
    let lens = |k: &str| v[k].as_str().map_or(0, str::len);
    eprintln!(
        "Reference {} aa, case {} aa.",
        lens("reference"),
        lens("case")
    );
    if v["changed"] == false {
        eprintln!("The case protein is the same as the reference.");
    }
    for c in v["changes"].as_array().into_iter().flatten() {
        if let Some(n) = c["label"].as_str() {
            eprintln!("Change: {n}");
        }
    }
    for n in v["notes"].as_array().into_iter().flatten() {
        eprintln!("Note: {}", n.as_str().unwrap_or(""));
    }
}

/// Files a comparison writes (`psplot_service::compare_files`).
const OUTPUTS: [&str; 11] = [
    "overlay.jpeg",
    "distance_map.jpeg",
    "confidence_map.jpeg",
    "distance_profile.jpeg",
    "residue_distances.csv",
    "model_robustness.csv",
    "case_aligned_to_reference.cif",
    "case_aligned_to_reference.pdb",
    "summary.txt",
    "summary.json",
    "params.json",
];

fn compare(a: &Args) -> Result<(), Error> {
    let mut opts: Vec<&str> = OPTS.to_vec();
    opts.retain(|o| !["--sequence", "--variant"].contains(o));
    a.only(&opts, &["--example", "--no-annotate", "--no-plddt"])?;
    let out = PathBuf::from(
        a.opt("--out")
            .ok_or_else(|| Error::Usage("--out DIR is needed".into()))?,
    );
    let pae = |k: &str| a.opt(k).map(read).transpose();
    let input = |path: &str, pae: Option<Vec<u8>>| -> Result<Input, Error> {
        let name = Path::new(path)
            .file_name()
            .map_or(path.to_string(), |n| n.to_string_lossy().to_string());
        Ok(Input {
            data: read(path)?,
            name,
            pae,
        })
    };
    let (reference, case) = match (a.files.as_slice(), a.flag("--example")) {
        ([r, c], false) => (input(r, pae("--ref-pae")?)?, input(c, pae("--case-pae")?)?),
        ([], true) if a.opt("--ref-pae").is_none() && a.opt("--case-pae").is_none() => {
            example_inputs()
        }
        ([], true) => return Err(Error::Usage("--example takes no PAE files".into())),
        _ => {
            return Err(Error::Usage(
                "give two files (REFERENCE CASE) or --example".into(),
            ))
        }
    };
    // the page's form fields, so that the command line and the app read options the same way
    let mut f: HashMap<String, String> = HashMap::new();
    for (opt, field) in [
        ("--chains", "chains"),
        ("--mark", "mark"),
        ("--focus", "focus"),
        ("--fit-region", "fit_region"),
        ("--min-plddt", "min_plddt"),
        ("--cutoff", "cutoff"),
        ("--cap", "cap"),
        ("--pairing", "pairing"),
        ("--view", "view"),
        ("--yaw", "yaw"),
        ("--pitch", "pitch"),
        ("--roll", "roll"),
        ("--zoom", "zoom"),
    ] {
        if let Some(v) = a.opt(opt) {
            f.insert(field.into(), v.into());
        }
    }
    if let Some(p) = a.opt("--pairing") {
        if p != "blosum" && p != "identity" {
            return Err(Error::Usage("--pairing is blosum or identity".into()));
        }
    }
    if a.flag("--no-annotate") {
        f.insert("annot".into(), "0".into());
    }
    if a.flag("--no-plddt") {
        f.insert("plddt".into(), "0".into());
    }
    if a.flag("--example") {
        f.insert("example".into(), "1".into());
    } else {
        f.insert("ref_name".into(), reference.name.clone());
        f.insert("case_name".into(), case.name.clone());
    }
    // results of two comparisons must not mix in one folder
    let earlier = std::fs::read_dir(&out)
        .map(|rd| {
            rd.flatten()
                .any(|e| OUTPUTS.contains(&e.file_name().to_string_lossy().as_ref()))
        })
        .unwrap_or(false);
    if earlier {
        return Err(Error::Failed(format!(
            "{} already holds FoldShift results; choose a new or empty folder",
            out.display()
        )));
    }
    let s = compare_files(&out, &reference, &case, &f).map_err(Error::Failed)?;
    for line in s["plain"].as_array().into_iter().flatten() {
        println!("{}", line.as_str().unwrap_or(""));
    }
    println!("Results: {}", out.display());
    Ok(())
}
