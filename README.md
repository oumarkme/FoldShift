# FoldShift

[![Release](https://img.shields.io/badge/release-v1.0.0-0072B2)](https://github.com/oumarkme/FoldShift/releases)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24522813-0072B2)](https://doi.org/10.5281/zenodo.24522813)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-009E73)](LICENSE)
[![Platforms](https://img.shields.io/badge/platforms-Windows%20x64%20%7C%20Windows%20ARM64%20%7C%20macOS%20ARM64%20%7C%20Linux%20CLI-555555)](https://github.com/oumarkme/FoldShift/releases)
[![Build](https://github.com/oumarkme/FoldShift/actions/workflows/release.yml/badge.svg)](https://github.com/oumarkme/FoldShift/actions/workflows/release.yml)

**See what a variant does to a predicted protein structure.** Version 1.0.0 · GPL-3.0-or-later · Status: stable. Before each release, every platform must give byte-identical results on the test data; the Windows x64 and Mac apps were also started by hand.

FoldShift compares two predicted structures of the same protein, a reference and a case (for example a patient variant). It lines them up, measures how far each residue moved, and draws four figures ready for a paper (88 mm wide, 300 dpi JPEG). It also prepares the reference and case protein sequences you paste into AlphaFold Server. It never predicts structures itself.

FoldShift is for clinical geneticists and biologists who need a quick answer without installing Python, PyMOL, or ChimeraX. On Windows and macOS it is one program of about 3 MB whose page opens in your web browser: no installation, no account, no command line. On Linux it is a command-line program with the same results.

## Download

Pick the row that matches your computer. Each download is one file; nothing else needs to be installed.

| Computer | Who should pick this | Download |
|---|---|---|
| **Windows (x64, 64-bit)** | Most Windows PCs and laptops (Intel or AMD processor). | [FoldShift for Windows x64](https://github.com/oumarkme/FoldShift/releases/download/v1.0.0/FoldShift_v1.0.0_windows_x64.exe) |
| **Windows (ARM64)** | Windows laptops with a Snapdragon or other ARM processor. | [FoldShift for Windows ARM64](https://github.com/oumarkme/FoldShift/releases/download/v1.0.0/FoldShift_v1.0.0_windows_arm64.exe) |
| **Mac (Apple Silicon)** | Macs with an Apple M-series chip (M1, M2, M3, M4, or later). | [FoldShift for Mac](https://github.com/oumarkme/FoldShift/releases/download/v1.0.0/FoldShift_v1.0.0_macos_arm64.zip) |
| **Linux (x64, command line)** | Linux servers and workstations. Command line only. | [foldshift for Linux](https://github.com/oumarkme/FoldShift/releases/download/v1.0.0/foldshift_v1.0.0_linux_x64) |

Older versions are on the [Releases page](https://github.com/oumarkme/FoldShift/releases). For other computers, [build it yourself](docs/BUILD.md).

## Get started

1. **Download** the program for your computer from the [table above](#download): one `.exe` file of about 3 MB for Windows, or a zip with `FoldShift.app` for Mac.
2. **Start it.** Your web browser then opens the FoldShift page.
   - Windows: double-click the exe. SmartScreen may warn on first start because the program is unsigned; choose "More info", then "Run anyway".
   - macOS: the app is not notarized by Apple, so macOS blocks the first start, and you must allow it once in System Settings. Since macOS 15 (Sequoia), Control-click → Open no longer skips this check.
     1. Unzip the download and move `FoldShift.app` to Applications.
     2. Double-click FoldShift. macOS reports that it cannot verify the app; choose **Done** (not Move to Trash).
     3. Open **System Settings → Privacy & Security** and scroll down to **Security**. Next to "FoldShift was blocked to protect your Mac", choose **Open Anyway**.
     4. Choose **Open Anyway** once more in the dialog that follows, then enter your password (or use Touch ID). Later starts open directly.
3. **Try the built-in example.** On the **Sequences** tab, type nothing and press **Get sequences**. On the **Compare** tab, choose no file and press **Compare**. Your own files go in the two boxes.

   The example compares human BSCL2 (NM_001122955.4) with its variant c.974dupG, p.(Ile326HisfsTer12), a frameshift that replaces residues 326-462 with 11 new ones. Over the 335 paired residues, the root-mean-square deviation (RMSD) is 17.29 Å and 36% of residues moved more than 2 Å. Read these with care: the reference's own models already differ by up to 12.50 Å and 83%, because large parts are predicted with low confidence.
4. **Close the browser tab** to quit. FoldShift stops a few seconds later, or after the comparison that is still being drawn. Your comparison history is deleted when the program closes.

## The four steps

The page has four tabs. Work from left to right. **Reset all** (top right) deletes every comparison and result of this session, clears the form, and starts clean; the downloaded transcript data stays. It waits while a comparison is running.

**1. Sequences** (optional; skip it if you already have the sequences)

![Sequences tab: transcript ID and the variants of the case](docs/img/foldshift_1_sequences.png)

- Enter an NCBI RefSeq transcript (`NM_000558.5`) or an Ensembl transcript (`ENST00000320868.9`). Other kinds of ID, including gene symbols, are not looked up. A variant pasted with the ID (`NM_000558.5:c.179G>A`) is read too.
- Only what NCBI and Ensembl provide now is looked up (Ensembl: the current version only). An ID with a version gets exactly that version, or an error.
- If a transcript cannot be looked up, the page says why and asks you to paste the sequence. You can also paste a DNA or protein sequence from the start.
- Enter the case variants: `c.179G>A`, `c.1A>G`, or `p.Val56_Lys62del`.
- Copy the reference and case proteins into AlphaFold Server and run them as two jobs. Download both result zips and do not unzip them.
- Not supported yet: intron or untranslated region (UTR) positions, protein frameshifts, gene symbols, and mitochondrial genes (another genetic code). A transcript with an incomplete coding sequence is refused, and so is an `ENST` transcript without an ATG start (use its `NM_` ID).

**2. Compare**

![Compare tab: drop the reference and the case, then press Compare](docs/img/foldshift_2_compare.png)

- The link on this tab opens [AlphaFold Server](https://alphafoldserver.com) to predict the structures.
- Drop the reference and one or more cases. Each can be an AlphaFold Server zip, or a `.cif` or `.pdb` file from any tool (ColabFold, ESMFold, Boltz, Chai-1, the AlphaFold database, or an experimental structure). Several cases are compared with the same reference.
- Optional: drop a predicted aligned error (PAE) file (`.json`, `.npy`, or `.npz`) next to its structure. FoldShift pairs it by file name and reports the mean PAE. Pickle files are refused because opening one can run code.
- Files with several chains (most experimental structures): type the chain letters, such as `A` or `A,B`, in **Chains**. Residue numbers you type anywhere are the numbers of the reference file (Phe508 is `508`), and results use them too. When both files are plain structures with the same numbering, residues are paired by number, so a disordered loop missing from one file cannot shift the pairing.
- Optional: type residues such as `1-210, 250` in "Align on residues" to choose which part is lined up. Leave it empty for automatic. "Zoom on residues" fades the rest and fills the picture with the residues you type. "Mark residues" (under Options) draws the residues you type, such as `58, 87` or `20-25`, as green spheres and lists their shifts under Residues. All three boxes take protein residue numbers, not `c.` positions (`c.120` lies in residue 40).
- Press **Compare**. A zip uses its best-ranked model; a plain file is used as it is.

**3. Results** (one block per case; on top four numbers, each with its published limit if there is one and the spread of the reference models: RMSD, median shift, share of residues moved over 2 Å, lDDT)

- **Values and limits:** a value past its limit is red. Click a value to see the limit and its source. Each limit is a number from a peer-reviewed paper on the variation between experimental structures; none is a validated test for variant effects. Values without such a number are never red ([limits](docs/METHODS.md#warning-limits)).
- **Sequence differences:** FoldShift compares the two sequences itself, names each change by its protein effect in HGVS style (substitution, deletion, duplication, insertion, `delins`, stop gain `Ter`, frameshift `fsTer`, or stop loss `extTer`), shows it aligned, and labels it in vermillion, the strongest color on the figures. The check box **Annotate sequence changes on the figures** (Compare and Results tabs, on by default) switches this off. Changes are found at the protein level; genomic structural or copy-number variants appear only through their effect on the protein sequence. With more than 12 separate differences, none is labeled.

![Results tab: key numbers and the four figures with save buttons](docs/img/foldshift_3_results.png)

- **Figures:** the four figures, each with its own **Save JPEG** button: reference and case, distance to reference, case confidence (pLDDT), and distance along the sequence. The **Save distance table (CSV)** button saves the per-residue table. Each button asks where to save the file. The **Summary** list explains the result in plain words.
- **Regions:** the aligned blocks with their RMSD alone and after the global fit. One click lines the structures up on a block, and "Automatic alignment" goes back.
- **Rotate:** drag to turn the structure, and hold **Shift** while dragging around the middle to roll it. The structure keeps its size and place while it turns. A fast outline stands in until you release the mouse. **Front**, **Side**, **Top**, the two roll buttons, **+**, **−**, and **Reset** also set the view. **Save JPEG** saves this view, and **Use in figures** redraws the structure figures from it; both cut off the empty margins.
- **Residues:** changed residues and those you typed in **Mark residues**, plus helix or strand changes.
- **Quality:** ranking score, pTM, mean pLDDT, and the noise between the reference's own models. A difference counts only if it is clearly larger than this noise.
- The run folder also holds `model_robustness.csv`, `summary.txt`, `summary.json`, and `case_aligned_to_reference.cif` (or `.pdb`).

**4. History**
- Reopen an earlier comparison of this session. In the Compare options, **Settings file → Save** stores your options in a JSON file that **Load** brings back later.

## Notes

- Mixed sources: if the reference and case come from different prediction tools, the summary warns that part of the difference may come from the method, not from the variant.
- No confidence values: experimental structures and files whose B-factors are not pLDDT are treated as fully confident, and the confidence figure is skipped. B-factors between 0 and 1 are read as pLDDT divided by 100.
- Start loss (`c.1A>G`) assumes translation starts at the first downstream in-frame Met. Check this for your gene.
- Internet: only the transcript lookup needs it (National Center for Biotechnology Information, NCBI, E-utilities first, the NCBI Datasets API if it is slow or fails; Ensembl REST for `ENST` IDs). Comparison works offline.
- Where files go: `%LOCALAPPDATA%\FoldShift` (Windows), `~/Library/Application Support/FoldShift` (macOS), `~/.local/share/FoldShift` (Linux). Set `PSPLOT_HOME` to change it.
- The page talks to the program through a port on this computer only (127.0.0.1). Other computers cannot reach it, and the program answers no other website open in the browser.
- Speed: FoldShift uses at most half of the computer's processor threads, so other programs stay responsive. A full comparison with four figures takes about 0.5 s with 8 threads and 1 s with 2 threads (hemoglobin test data, Linux, 2026-12-09).

## Command line (Linux)

`foldshift` (from the Releases page, one static file for any Linux x64; make it runnable with `chmod +x` after download) gives the same sequences and the same output files as the app, byte for byte:

    foldshift sequence NM_000558.5 --variant 'c.179G>A' --out hba1.fasta
    foldshift compare reference.zip case.zip --out results/ --mark 60
    foldshift compare --example --out example/
    foldshift --help                      # every option

`sequence` writes the reference and case protein as FASTA and prints the changes and notes. `compare` writes the four figures, the tables, the aligned case model, and the summary into the folder. Quote variants that contain `>`, or the shell reads it as a redirection. The command line also builds on Windows and macOS ([build it yourself](docs/BUILD.md)).

## Examples

Ten comparisons of real structures (CFTR, BRAF, KRAS, hemoglobin, p53, T4 lysozyme, H-NOX) show each function with settings and results: [docs/EXAMPLES.md](docs/EXAMPLES.md).

## Methods and limits

FoldShift pairs residues by global alignment (Gotoh, BLOSUM62), lines up the structures by least-squares superposition (Horn) on well-predicted residues, and reports RMSD, lDDT-Cα, a TM-score lower bound, and secondary-structure changes. Helix and strand assignment, the pruning cutoff, and the "moved, low confidence" flag are our own rules and are not validated against benchmarks. Each method, its parameters, references with DOIs, and the list of unvalidated rules are in [docs/METHODS.md](docs/METHODS.md).

All code is written for this project. We chose the features by reading what PyMOL and ChimeraX offer. We do not copy, link, call, or ship any code of either program. The embedded font is DejaVu Sans (see `THIRD_PARTY_NOTICES.md`).

## Develop

    cargo test --workspace --release      # uses the open data in test/data
    cargo clippy --workspace --all-targets -- -D warnings && cargo fmt --check
    cargo run --release -p psplot_cli -- compare --example --out /tmp/example
    cargo run --release -p psplot_app -- --no-browser --port 8770   # the app, without opening a browser
    scripts/check_outputs.sh <FoldShift app> <new folder>           # every output of fixed test runs
    CARGO_TARGET_DIR=<local dir> scripts/build_windows.sh           # Windows exe into dist/

Five crates: `core` (sequences, comparison), `render` (figures), `service` (every action of the page), and two programs on top of them, `app` (`FoldShift`: a local server for the page, Windows and macOS) and `cli` (`foldshift`). The Rust toolchain is pinned in `rust-toolchain.toml`. On a version tag, the CI (`.github/workflows/release.yml`) builds Windows x64, Windows ARM64, macOS Apple Silicon, and the Linux command line, and publishes them only if all four give byte-identical results on the test data. Other platforms are in [docs/BUILD.md](docs/BUILD.md). Report bugs or ask questions in the project's issue tracker.

## Citation

If you use FoldShift, please cite it:

> Ou, J.-H. (2026). *FoldShift* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24522813

GitHub's "Cite this repository" button reads `CITATION.cff` and gives the same reference in APA and BibTeX.

## License

GNU General Public License, version 3 or (at your option) any later version (GPL-3.0-or-later), see `LICENSE`. Copyright 2026 Jen-Hsiang Ou. Versions up to 0.8.2 were released under the MIT license.

## Contact

Maintainer: Jen-Hsiang Ou, Ph.D., Department of Medical Genetics, National Taiwan University Hospital, <oumark.me@outlook.com>. For bugs and feature requests, open an issue on GitHub.
