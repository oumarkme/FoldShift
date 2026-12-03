# Third-party notices

## DejaVu Sans (`crates/render/assets/DejaVuSans.ttf`)

Embedded for figure text, as a subset without hinting (Latin, Greek, Cyrillic, punctuation, arrows, and mathematical
signs), made from DejaVu Sans with `pyftsubset` (fontTools):
`--unicodes=U+0020-024F,U+0300-036F,U+0370-03FF,U+0400-045F,U+2000-206F,U+2070-209F,U+20AC,U+2100-214F,U+2190-21FF,U+2200-22FF,U+25A0-25FF,U+FFFD --no-hinting --desubroutinize --legacy-kern`. DejaVu fonts are based on Bitstream Vera, copyright Bitstream, Inc.; the DejaVu changes are in the
public domain. The font license allows use and redistribution, including embedding in software, with the copyright notice
kept. Full text: https://dejavu-fonts.github.io/License.html

## Built-in example (`crates/app/assets/demo-bscl2_*.zip`)

AlphaFold Server output, embedded in the program and provided under the AlphaFold Server Output Terms of Use
(https://alphafoldserver.com/output-terms): non-commercial use only, not for clinical use. Reduced as described in
`crates/app/assets/README.md`. The MIT license of this project does not apply to these two files, or to the picture of
their results, `docs/img/foldshift_3_results.png`.

## Rust crates

The program statically links open-source Rust crates (for example `tiny_http`, `ureq`, `zip`, `serde`, `ab_glyph`,
`jpeg-encoder`). Checked with `cargo metadata` (170 packages including optional ones): all are MIT, Apache-2.0, BSD, ISC, Zlib or similar permissive licenses; two certificate-data crates use CDLA-Permissive-2.0, and one crate offers LGPL only as an extra option beside MIT. `Cargo.lock` fixes the versions.
