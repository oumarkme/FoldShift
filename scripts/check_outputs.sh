#!/usr/bin/env bash
# Runs fixed comparisons and sequence requests through the app's HTTP interface and keeps every output, so that the
# outputs of two builds (or two platforms) can be compared file by file: `diff -r <out1> <out2>` must show nothing.
# Works in bash on Linux, macOS, and Windows (Git Bash). Needs curl.
# Usage: scripts/check_outputs.sh <FoldShift app> <new output folder> [port]
set -euo pipefail
bin=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
mkdir "$2"; out=$(cd "$2" && pwd); port=${3:-8771}
data=$(cd "$(dirname "$0")/../test/data" && pwd)
home=$(mktemp -d)
native() { if command -v cygpath >/dev/null; then cygpath -w "$1"; else echo "$1"; fi; }
PSPLOT_HOME=$(native "$home") "$bin" --no-browser --port "$port" >/dev/null 2>&1 &
pid=$!; trap 'kill $pid 2>/dev/null || true; rm -rf "$home"' EXIT
u=http://127.0.0.1:$port
for _ in $(seq 50); do curl -sf "$u/api/version" >/dev/null && break; sleep 0.2; done
ping() { curl -s -X POST "$u/api/ping" >/dev/null || true; }
cd "$data" # file names without folders: curl in Git Bash does not take /c/... paths
run() { # name, curl -F arguments...
  local name=$1; shift; ping
  local id st=""; id=$(curl -s "$@" "$u/api/compare" | sed -n 's/.*"job":"\([0-9a-f]*\)".*/\1/p')
  [ -n "$id" ] || { echo "no job for $name" >&2; exit 1; }
  for _ in $(seq 600); do st=$(curl -s "$u/api/job/$id"); case $st in *'"done"'*|*'"error"'*) break;; esac; sleep 0.5; ping; done
  case $st in *'"done"'*) ;; *) echo "$name did not finish: $st" >&2; exit 1;; esac
  mkdir "$out/$name"; echo "$st" > "$out/$name/job.json"
  cp "$home"/runs/s*/"$id"/* "$out/$name/"
  rm -f "$out/$name"/{ref,case}.{zip,name,pae}
  curl -s "$u/api/view?job=$id&kind=overlay&yaw=30&pitch=20&roll=10&zoom=1.5" > "$out/$name/view.jpeg"
  curl -s "$u/api/view?job=$id&kind=distance&yaw=-40&dl=1" > "$out/$name/view_dl.jpeg"
  curl -s "$u/api/viewdata?job=$id&kind=overlay" > "$out/$name/viewdata.json"
}
run example -F example=1
run hba_default -F ref_zip=@fold_hba_reference.zip -F ref_name=fold_hba_reference.zip -F case_zip=@fold_hba_case.zip -F case_name=fold_hba_case.zip
run hinge_opts -F ref_zip=@hba1_ref.zip -F ref_name=hba1_ref.zip -F case_zip=@hba1_del_hinge.zip -F case_name=hba1_del_hinge.zip -F mark=60 -F fit_region=1-50 -F focus=40-80 -F cutoff=1.5 -F pairing=identity
run truncation -F ref_zip=@hba1_ref.zip -F ref_name=hba1_ref.zip -F case_zip=@hba1_trunc.zip -F case_name=hba1_trunc.zip
run pdb_plain -F ref_zip=@1L63.pdb -F ref_name=1L63.pdb -F case_zip=@1L90.pdb -F case_name=1L90.pdb -F annot=0 -F plddt=0
run cif_pae -F ref_zip=@AF-P69905-F1-model_v6.cif -F ref_name=AF-P69905-F1-model_v6.cif -F ref_pae=@AF-P69905-F1-predicted_aligned_error_v6.json -F case_zip=@fold_hba_case.zip -F case_name=fold_hba_case.zip -F view=1 -F cap=5 -F min_plddt=50
ping
curl -s -X POST -H 'Content-Type: application/json' -d '{"example":true}' "$u/api/sequence" > "$out/sequence_example.json"
curl -s -X POST -H 'Content-Type: application/json' -d '{"sequence":"ATGGTGCTGTCTCCTGCCGACAAGACCAACGTCAAGGCCGCCTGGGGTAAGGTCGGCGCGCACGCTGGCGAGTATGGTGCGGAGGCCCTGTAA","variants":"c.10T>A\nc.20del"}' "$u/api/sequence" > "$out/sequence_pasted.json"
echo "$(find "$out" -type f | wc -l | tr -d ' ') output files in $out"
