#!/usr/bin/env bash
# ==========================================================================
# run_pipeline.sh - reproducible GC-composition and GC-skew analysis of
# bacterial chromosomes.
#
# Steps
#   1. read a list of NCBI RefSeq accessions;
#   2. download each annotated chromosome from NCBI E-utilities (GenBank
#      with sequence), caching it and checking it is valid;
#   3. record a SHA-256 checksum of every input file;
#   4. run src/genome_analysis.py on each genome;
#   5. run src/plot_results.py to combine results and draw figures;
#   6. record software versions so the run can be repeated exactly.
#
# Usage: ./run_pipeline.sh -e you@example.com [-a accessions.txt]
#                          [-o results] [-w 10000] [-f] [-h]
#
# Exit codes
#   0  success
#   1  bad command-line arguments or missing dependency
#   3  a download failed or a downloaded file was not valid GenBank
#   4+ passed through from the Python scripts (see their headers)
# ==========================================================================
set -euo pipefail

readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly EUTILS="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# ---- defaults (overridable on the command line) ---------------------------
ACCESSIONS="${SCRIPT_DIR}/config/accessions.txt"
OUTDIR="${SCRIPT_DIR}/results"
WINDOW=10000
EMAIL=""
FORCE=0

usage() {
    cat <<EOF
Usage: $(basename "$0") -e EMAIL [options]

Required:
  -e EMAIL       contact e-mail sent to NCBI (required by their usage policy)

Options:
  -a FILE        file of accessions, one per line, '#' for comments
                 (default: config/accessions.txt)
  -o DIR         output directory (default: results)
  -w BP          GC-skew window size in bp (default: 10000)
  -f             force re-download even if a valid cached copy exists
  -h             show this help and exit
EOF
}

log()  { printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$*" >&2; }
die()  { local code="$1"; shift; log "ERROR: $*"; exit "$code"; }

# ---- argument parsing -----------------------------------------------------
parse_args() {
    while getopts ":a:o:w:e:fh" opt; do
        case "$opt" in
            a) ACCESSIONS="$OPTARG" ;;
            o) OUTDIR="$OPTARG" ;;
            w) WINDOW="$OPTARG" ;;
            e) EMAIL="$OPTARG" ;;
            f) FORCE=1 ;;
            h) usage; exit 0 ;;
            :) usage; die 1 "option -$OPTARG needs a value" ;;
            \?) usage; die 1 "unknown option -$OPTARG" ;;
        esac
    done
    [[ -n "$EMAIL" ]]               || { usage; die 1 "an e-mail address (-e) is required"; }
    [[ "$EMAIL" == *@*.* ]]         || die 1 "'$EMAIL' does not look like an e-mail address"
    [[ -f "$ACCESSIONS" ]]          || die 1 "accession file not found: $ACCESSIONS"
    [[ "$WINDOW" =~ ^[1-9][0-9]*$ ]] || die 1 "window size must be a positive integer, got '$WINDOW'"
}

check_dependencies() {
    local cmd
    for cmd in curl python3; do
        command -v "$cmd" >/dev/null 2>&1 || die 1 "required command not found: $cmd"
    done
    python3 -c "import Bio, numpy, pandas, matplotlib, scipy" 2>/dev/null \
        || die 1 "Python libraries missing; run: pip install -r requirements.txt"
}

# Portable SHA-256 (sha256sum on Linux, shasum on macOS).
sha256() {
    if command -v sha256sum >/dev/null 2>&1; then sha256sum "$@"; else shasum -a 256 "$@"; fi
}

# Read accessions, ignoring blank lines and comments.
read_accessions() {
    grep -v '^[[:space:]]*#' "$ACCESSIONS" | awk 'NF {print $1}'
}

# A valid GenBank download starts with LOCUS, has an ORIGIN (sequence)
# section, and its last non-blank line is the '//' record terminator
# (NCBI appends a blank line after it).
is_valid_genbank() {
    local file="$1"
    [[ -s "$file" ]] \
        && head -n 1 "$file" | grep -q '^LOCUS' \
        && grep -q '^ORIGIN' "$file" \
        && grep -v '^[[:space:]]*$' "$file" | tail -n 1 | grep -q '^//'
}

fetch_genome() {
    local acc="$1" dest="$2"
    if [[ $FORCE -eq 0 ]] && is_valid_genbank "$dest"; then
        log "using cached $acc"
        return 0
    fi
    log "downloading $acc from NCBI"
    local tmp="${dest}.part"
    if ! curl --fail --silent --show-error --retry 3 --retry-delay 5 \
            --get "$EUTILS" \
            --data-urlencode "db=nuccore" \
            --data-urlencode "id=${acc}" \
            --data-urlencode "rettype=gbwithparts" \
            --data-urlencode "retmode=text" \
            --data-urlencode "tool=ccs_gc_pipeline" \
            --data-urlencode "email=${EMAIL}" \
            -o "$tmp"; then
        rm -f "$tmp"
        die 3 "download failed for $acc"
    fi
    is_valid_genbank "$tmp" || { rm -f "$tmp"; die 3 "$acc: download is not a complete GenBank record"; }
    mv "$tmp" "$dest"
    sleep 1   # stay well inside NCBI's limit of 3 requests per second
}

record_environment() {
    local envfile="$1"
    {
        echo "run_date: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
        echo "host: $(uname -srm)"
        echo "bash: ${BASH_VERSION}"
        echo "curl: $(curl --version | head -n 1)"
        echo "python: $(python3 --version 2>&1)"
        python3 - <<'PY'
import Bio, numpy, pandas, matplotlib, scipy
for m in (Bio, numpy, pandas, matplotlib, scipy):
    print(f"{m.__name__}: {m.__version__}")
PY
        echo "window_bp: ${WINDOW}"
        echo "accessions: $(read_accessions | tr '\n' ' ')"
    } > "$envfile"
}

main() {
    parse_args "$@"
    check_dependencies

    local acc data_dir="${OUTDIR}/data" per_genome="${OUTDIR}/per_genome"
    mkdir -p "$data_dir" "$per_genome"

    local accs=()
    while IFS= read -r acc; do accs+=("$acc"); done < <(read_accessions)
    [[ ${#accs[@]} -gt 0 ]] || die 1 "no accessions listed in $ACCESSIONS"
    log "analysing ${#accs[@]} genomes"

    local gb status
    for acc in "${accs[@]}"; do
        gb="${data_dir}/${acc}.gb"
        fetch_genome "$acc" "$gb"
        # Run the analysis; capture its exit code instead of letting set -e abort
        # silently, so the user is told which genome failed and why.
        status=0
        python3 "${SCRIPT_DIR}/src/genome_analysis.py" "$gb" \
            -o "$per_genome" -w "$WINDOW" || status=$?
        [[ $status -eq 0 ]] || die "$status" "genome_analysis.py failed on $acc (exit $status)"
    done

    (cd "$data_dir" && sha256 ./*.gb) > "${OUTDIR}/checksums.sha256"
    record_environment "${OUTDIR}/environment.txt"

    status=0
    python3 "${SCRIPT_DIR}/src/plot_results.py" -r "$per_genome" -o "$OUTDIR" || status=$?
    [[ $status -eq 0 ]] || die "$status" "plot_results.py failed (exit $status)"

    log "done - results in ${OUTDIR}"
}

main "$@"
