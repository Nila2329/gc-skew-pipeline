# GC composition and replication-origin analysis of bacterial chromosomes

A reproducible pipeline (Bash + Python) that downloads six complete bacterial
chromosomes from NCBI and, for each one:

* measures genome GC content and GC at codon positions 1, 2 and 3;
* draws a neutrality plot (GC12 against GC3) to compare mutation pressure with selection;
* predicts the replication origin from the minimum of the cumulative GC skew,
  and checks the prediction against the annotated *dnaA* gene.

## Requirements

* Bash 3.2 or later, `curl`, Python 3.11 or later
* Python libraries: `pip install -r requirements.txt`
* Internet access to `eutils.ncbi.nlm.nih.gov` (only for the first run; downloads are cached)

## Report

The coursework report is in [`docs/report.pdf`](docs/report.pdf). Results from the submitted run (figures, `summary.tsv`, checksums and software versions) are in `results/`; the downloaded genomes are not stored in the repository and are fetched again by the pipeline.

## Run it

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
./run_pipeline.sh -e your.name@herts.ac.uk          # full analysis, about 1-2 minutes
pytest -q                                           # 16 tests, no network needed
```

Options: `-a accessions file`, `-o output dir`, `-w skew window (bp)`, `-f` force re-download, `-h` help.

## Run it on GitHub

* **Codespaces:** Code → Codespaces → Create codespace on main. Libraries install automatically; then run `bash run_pipeline.sh -e you@example.com` in the terminal.
* **Actions:** every push to `main` runs the tests and the full analysis. Open the Actions tab, pick the latest run, and download `pipeline-results` (figures, tables, report and code file).

## Outputs (in `results/`)

| File | Contents |
|---|---|
| `summary.tsv` | one row per genome: GC, GC1-3, neutrality slope, predicted ori/ter, distance to *dnaA* |
| `cross_genome_stats.txt` | regression of mean GC3 and GC12 on genome GC |
| `fig1_cumulative_skew.png` | cumulative GC skew, predicted origin and *dnaA* |
| `fig2_neutrality.png` | neutrality plots |
| `fig3_gc3_vs_genome_gc.png` | GC3 and GC12 against genome GC |
| `per_genome/` | per-gene and per-window tables |
| `checksums.sha256`, `environment.txt` | input checksums and software versions for the run |

## Layout

```
run_pipeline.sh          orchestration: arguments, download, validation, provenance
src/genome_analysis.py   per-genome analysis (GenomeAnalyser class, exceptions, CLI)
src/plot_results.py      aggregation, statistics and figures (ResultSet class, CLI)
tests/                   pytest suite and a synthetic-genome generator
make_submission.sh       builds submission_code.txt ('----- 8< --- name --------' headers)
unpack_submission.py     recreates every file from submission_code.txt
report/build_report.py   builds the report PDF from results/ (python3 report/build_report.py -r results -o report.pdf)
config/accessions.txt    the six genomes analysed
```

## Exit codes

`0` success · `1` bad shell arguments or missing dependency · `2` bad Python arguments ·
`3` missing, failed or invalid input file · `4` biological validation failure.
