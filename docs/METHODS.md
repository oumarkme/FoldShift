# FoldShift: methods and references

## Method

- Global sequence alignment (affine gaps, free end gaps) pairs reference and case residues.
- Superposition uses identical residues with pLDDT of at least 70 and iterative pruning of pairs beyond 2 Å (a standard outlier-pruning fit). The fit is started from the whole set and from each contiguous alignment block (split between chains), so a domain
  that swings does not spoil it. Every block is also fitted alone and reported next to the global-fit RMSD.
- Both RMSDs are reported: over the fitted pairs and over all aligned pairs. The other AlphaFold models of the
  reference, compared with its best model, give the noise level of the method.
- Residues are paired with BLOSUM62 (identity pairing is an option). lDDT-C-alpha (cutoffs 0.5, 1, 2, 4 A, inclusion
  radius 15 A) does not depend on the superposition. Residues that moved more than 5 A but have pLDDT below the fit limit in
  either model are flagged "moved, low confidence". Helix, strand and loop are assigned from C-alpha geometry for both models
  and changed stretches (three or more residues) are listed; this is a simple geometric rule, not DSSP.
- Several chains are read in file order, bonds are never drawn across chains, and the chain-aware residue table is in the CSV.
- Start loss (`c.1A>G`) assumes translation from the first downstream in-frame Met; check this.
- Figures come from a built-in software renderer (ribbons from C-alpha geometry, soft ambient shading and outlines).
  Colors are Okabe-Ito and viridis.

## Sequence differences

Changes follow from the two protein sequences (files paired by residue numbers: from those pairs). Touching changes are
joined. An insertion or deletion is also joined with a change up to two
unchanged residues away; separate substitutions stay separate. Names follow the Human Genome Variation Society (HGVS) protein style, with the HGVS
rule that places a deletion or duplication in a repeat at its last possible position; the alignment gap may sit a few
residues earlier. If under half of the paired residues after a change are identical, the rest is reported as one change.
The names are deduced from the residues present in the two files. A single deletion, insertion, or duplication follows
from the common start and end of the two sequences. A frameshift is reported when both ends differ and no run of five
identical residues follows the first difference, or when ten or more reference residues are replaced by a tail of one
or two. In a test on random coding sequences, 158 of 72,517 frameshifting 1-2 bp variants (0.22%) got another name;
all 1,265 such variants of *HBA1* were named correctly. Check a name against the DNA change when you have it. With several chains, each reference chain is compared with one case chain: first the chain with the same letter and
(at least 95%) the same sequence at a similar length (80%), otherwise the one with the largest share of identical residues; a chain below 30% to
every case chain stays unpaired. The summary and the change names use the numbers of each chain; the residue table, the
profile, and the residue boxes count positions across all chains. Which copy of an identical chain corresponds to which in space is not tested. In a plain
structure file a jump in the residue numbers is not reported as a deletion, but an unresolved end of an experimental
structure can still appear as one. Protein sequences alone cannot separate every case, for example an added residue
that repeats the last one is named a duplication.

Names describe the protein, not the DNA: a one-base duplication that shifts the reading frame is a frameshift, such as
`p.(Ile20HisfsTer12)`, where 12 counts to the new stop starting at the first changed residue. A stop gain is written
`p.(Trp24Ter)`, not as a deletion, and a stop loss `p.(Ter110GlnextTer17)`. The names are deduced from the two
sequences, without RNA or protein evidence, so they are in parentheses as HGVS advises.
See https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/.
With more than 12 separate changes, none is labeled. For two plain files paired by residue numbers, only substitutions
are reported, because missing residues are usually parts that were not modeled.

## Warning limits

We found no peer-reviewed, validated cutoff for deciding that a reference and a variant structure differ. The limits
below are numbers from peer-reviewed papers that describe how much experimental structures of the same protein vary.
A value above its limit is shown in red. It is not a statistical test or a statement about pathogenicity, and the numbers
were not derived from AlphaFold predictions or variants.

| Value | Red above | What the paper reports |
|---|---|---|
| RMSD, whole structure and regions | 1.13 Å | 75% of rigid proteins have a largest RMSD between conformers below this (Monzon et al., 2017) |
| Residues moved over 2 Å | 5% | Share of C-alpha atoms that differ by over 2 Å between crystal structures in different space groups (Terwilliger et al., 2024) |
| Shift of a listed residue | 2 Å | The same distribution (Terwilliger et al., 2024) |

The page gives no verdict. Under RMSD and the share of moved residues it shows the limit and the largest value among the
reference's other models (each compared with its best model over the same residues as the case), so that the reader can
judge. Median shift, lDDT (whole structure and per residue), and pLDDT are never red. A whole-structure value above its
limit and above the reference models is red; one above its limit but not above the reference models is gray. The
principle, judging a mutant against the variation among structures of the same sequence, follows Shanthirabalan et al.
(2018). They compared experimental structures with a per-position empirical p-value; we apply the idea to AlphaFold
models with the maximum over the other models, which they did not test. Files with one
model have no such figure. Per-region and per-residue values are not corrected for it.

- Monzon, A. M., Zea, D. J., Fornasari, M. S., Saldaño, T. E., Fernandez-Alberti, S., Tosatto, S. C. E., & Parisi, G.
  (2017). Conformational diversity analysis reveals three functional mechanisms in proteins. *PLoS Computational
  Biology, 13*(2), e1005398. https://doi.org/10.1371/journal.pcbi.1005398 (PMID 28192432)
- Shanthirabalan, S., Chomilier, J., & Carpentier, M. (2018). Structural effects of point mutations in proteins.
  *Proteins, 86*(8), 853-867. https://doi.org/10.1002/prot.25499 (PMID 29569365)
- Terwilliger, T. C., et al. (2024). AlphaFold predictions are valuable hypotheses and accelerate but do not replace
  experimental structure determination. *Nature Methods, 21*(1), 110-116. https://doi.org/10.1038/s41592-023-02087-4
  (PMID 38036854)

## Colors

In the overlay the case is solid gray and drawn in front, and the reference is translucent blue; reference residues with
no counterpart in the case are solid blue. Sequence changes are vermillion, with a filled label. The order of emphasis is
the change, then the case, then the reference. The distance and confidence figures use a faded gray reference and a
viridis case. Categorical colors are Okabe-Ito colors and grays.

## Develop

    cargo test --workspace --release      # uses the open data in test/data (included)
    cargo clippy --workspace --all-targets -- -D warnings && cargo fmt --check
    cargo run --release -p psplot         # --no-browser --port N for tests
    CARGO_TARGET_DIR=/tmp/target scripts/build_windows.sh   # Windows x64 exe into dist/
    cargo build --release -p psplot --features window       # optional native window (Windows, macOS); not tested yet

macOS (Apple Silicon) is built by `.github/workflows/release.yml` on a GitHub macOS runner (it cannot be cross-built from
Linux).

## Independence and licenses

All code is written for this project (MIT license, see `LICENSE`). The feature set was chosen by reading what PyMOL and
ChimeraX offer (superposition with pruning, per-residue distances, ribbon views). No source code, library, or script of
either program is copied, linked, called, or shipped. The embedded font is DejaVu Sans, see `THIRD_PARTY_NOTICES.md`.

### Methods and references

Each method below was implemented from its publication. Identifiers were checked against PubMed, the publisher, or the
journal record.

- Affine-gap sequence alignment (Gotoh): Gotoh, O. (1982). An improved algorithm for matching biological sequences.
  *Journal of Molecular Biology, 162*(3), 705-708. https://doi.org/10.1016/0022-2836(82)90398-9
- Least-squares superposition with unit quaternions (Horn): Horn, B. K. P. (1987). Closed-form solution of absolute
  orientation using unit quaternions. *Journal of the Optical Society of America A, 4*(4), 629-642.
  https://doi.org/10.1364/JOSAA.4.000629
- BLOSUM62 residue pairing: Henikoff, S., & Henikoff, J. G. (1992). Amino acid substitution matrices from protein blocks.
  *Proceedings of the National Academy of Sciences, 89*(22), 10915-10919. https://doi.org/10.1073/pnas.89.22.10915 (PMID 1438297)
- lDDT: Mariani, V., Biasini, M., Barbato, A., & Schwede, T. (2013). lDDT: a local superposition-free score for comparing
  protein structures and models using distance difference tests. *Bioinformatics, 29*(21), 2722-2728.
  https://doi.org/10.1093/bioinformatics/btt473 (PMID 23986568). We use the thresholds 0.5, 1, 2 and 4 Å and the 15 Å
  inclusion radius from the paper, but on C-alpha atoms only (the paper's default uses all atoms and notes a C-alpha
  option), so the value is reported as lDDT-C-alpha and is not comparable with all-atom lDDT. It is computed over aligned residue pairs only.
- TM-score: Zhang, Y., & Skolnick, J. (2004). Scoring function for automated assessment of protein structure template
  quality. *Proteins, 57*(4), 702-710. https://doi.org/10.1002/prot.20264 (PMID 15476259; erratum
  https://doi.org/10.1002/prot.21643). We use eq. 1 and eq. 5 of the paper (d0 = 1.24 (L - 15)^(1/3) - 1.8, L = reference
  length, with L set to at least 19 to keep d0 positive), but evaluate them under our own superposition, not the maximum over
  all superpositions that the paper defines. The value is therefore a lower bound of the TM-score.
- AlphaFold Server models (the input of the comparison): Abramson, J., et al. (2024). Accurate structure prediction of
  biomolecular interactions with AlphaFold 3. *Nature, 630*(8016), 493-500. https://doi.org/10.1038/s41586-024-07487-w
  (PMID 38718835)

### Our own rules, without a literature source

These are heuristics of this program and have not been validated against published benchmarks:
- Helix and strand assignment from C-alpha distances (helix: i to i+3 and i+4 distances; strand: i to i+2 above 6.2 Å;
  runs shorter than 5 and 3 residues dropped). Tested only on ideal helix and strand coordinates, not against DSSP.
- Iterative pruning of residue pairs beyond 2 Å and the pLDDT limit of 70 for the fit.
- The "moved and low confidence" flag (more than 5 Å and pLDDT below the fit limit).
- The color palettes follow the lab plotting rules (Okabe-Ito, viridis); no reference is cited here.
