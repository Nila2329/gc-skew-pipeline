#!/usr/bin/env bash
# make_submission.sh - concatenate every source file into one text file.
#
# Format (Python EBNF notation):
#   codefile:    (fileheader filecontent)+
#   fileheader:  '----- 8< --- ' filename ' --------' NEWLINE
#   filename:    <relative path of the file>
#   filecontent: <content of the file>
#
# The header marker is assembled from pieces below, so no source file
# (including this one) contains a line matching the header pattern.
#
# Usage: ./make_submission.sh [output_file]   (default: submission_code.txt)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

out="${1:-submission_code.txt}"
files=(run_pipeline.sh
       src/genome_analysis.py
       src/plot_results.py
       tests/test_pipeline.py
       tests/make_test_genome.py
       config/accessions.txt
       requirements.txt
       make_submission.sh
       unpack_submission.py
       report/build_report.py)

dashes5="-----"
dashes8="--------"
marker="8<"

: > "$out"
for f in "${files[@]}"; do
    [[ -f "$f" ]] || { echo "missing $f" >&2; exit 1; }
    printf '%s %s --- %s %s\n' "$dashes5" "$marker" "$f" "$dashes8" >> "$out"
    cat "$f" >> "$out"
    # guarantee the next header starts on its own line
    [[ -z "$(tail -c 1 "$f")" ]] || printf '\n' >> "$out"
    printf '\n' >> "$out"
done
echo "wrote $out (${#files[@]} files, $(wc -l < "$out") lines)"
