# Built-in example

`demo-bscl2_transcript.tsv` is the NCBI RefSeq transcript NM_001122955.4 (https://www.ncbi.nlm.nih.gov/nuccore/NM_001122955.4),
used when the Sequences step gets no input.

`demo-bscl2_reference.zip` and `demo-bscl2_case.zip` are compared when no file is chosen: human BSCL2
(NM_001122955.4, 462 residues) and c.974dupG, p.(Ile326HisfsTer12), predicted once each with AlphaFold Server
(https://alphafoldserver.com) by the maintainer.

They are AlphaFold Server output, provided under the AlphaFold Server Output Terms of Use (`terms_of_use.md` in each
zip; https://alphafoldserver.com/output-terms): non-commercial use only, and not for clinical use. They are not covered
by the GPL-3.0-or-later license of this project.

Modifications: each zip keeps only what the program reads. All five model files (only C-alpha atoms in models 1 to 4),
the confidence summary and the predicted aligned error of model 0 (the best-ranked one), and the terms file. The MSA,
template, job request, and other data files were removed.
