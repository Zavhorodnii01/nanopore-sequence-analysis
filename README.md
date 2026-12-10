# Nanopore Sequence Analysis

Research web application and pipeline for detecting virulence factors and antimicrobial resistance (AMR) genes in bacterial Oxford Nanopore sequencing data. It computes read statistics, optionally assembles reads with **Flye** or **Unicycler**, aligns reads or contigs against **VFDB** (Virulence Factor Database) and **CARD** (Comprehensive Antibiotic Resistance Database) using **BLAST+** (`blastn`), groups retained hits by curated functional categories and ARO drug classes, computes an unweighted/weighted **0–100 composite pathogenicity score** with built-in interpretation limits, and writes interactive **HTML** and **JSON** reports.

> **Research use only:** This software was built for a bachelor diploma thesis (*Detection of the pathogenicity in the clinical microbial Nanopore sequencing*, Wrocław University of Science and Technology). It is not a validated clinical diagnostic aid.

The backend is a Python **FastAPI** service backed by **SQLite** (`SQLAlchemy`). The frontend is a **React + TypeScript** single-page application served directly by FastAPI once built.

---

## Quick Start (Once Tools & Databases Are Installed)

```bash
git clone https://github.com/Zavhorodnii01/nanopore-sequence-analysis.git
cd nanopore-sequence-analysis
chmod +x run_local.sh
./run_local.sh
```

`run_local.sh` creates `.venv`, installs `requirements.txt`, builds `frontend/dist` (if missing), starts the server on `http://localhost:8000`, and opens your browser. If you have not installed the bioinformatics tools (`blastn`, `flye`, `unicycler`) or seeded VFDB/CARD yet, follow Steps 1–4 below first.

---

## Step 1: Install System Prerequisites & External Bioinformatics Tools

You need:
- **Python 3.10 or newer**
- **Node.js 20 or newer** (and `npm`) to build the React frontend
- **BLAST+** (`blastn`, `makeblastdb`) — required for all gene searches
- **Flye** (`flye`) and **Unicycler** (`unicycler`) — required only if you run assembly (`auto`, `flye`, or `unicycler` modes; read-only alignment with `none` works without assemblers)

### Option A: Conda / Micromamba environment (recommended on Linux & macOS)

Using [`micromamba`](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) or `conda` with `conda-forge` and `bioconda`:

```bash
conda create -n nanopore-env -c conda-forge -c bioconda \
  python=3.11 nodejs=20 blast=2.16.0 flye=2.9.5 unicycler=0.5.1
conda activate nanopore-env
```

*(Note: on Apple Silicon Macs, some older Bioconda binaries may require `CONDA_SUBDIR=osx-64` if `flye`/`unicycler` packages are unavailable for `osx-arm64`.)*

### Option B: Homebrew (macOS) / APT (Ubuntu/Debian)

- **macOS (Homebrew):**
  ```bash
  brew install python@3.11 node blast
  # Install Flye and Unicycler via conda/bioconda or pip/source if assembly is needed
  ```
- **Ubuntu / Debian:**
  ```bash
  sudo apt-get update && sudo apt-get install -y python3 python3-venv nodejs npm ncbi-blast+
  ```

Verify that the tools are on your `PATH`:

```bash
python3 --version
node --version
blastn -version
flye --version        # optional if only aligning raw reads/contigs
unicycler --version   # optional if only aligning raw reads/contigs
```

---

## Step 2: Clone the Repository & Install Application Dependencies

```bash
git clone https://github.com/Zavhorodnii01/nanopore-sequence-analysis.git
cd nanopore-sequence-analysis

# 1. Python environment
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

# 2. Build the React frontend once (FastAPI serves frontend/dist at http://localhost:8000)
cd frontend
npm ci
npm run build
cd ..
```

---

## Step 3: Download & Seed Reference Databases (VFDB + CARD + ARO)

Reference FASTA and ontology files are **not** committed to Git. Download them into `data/vfdb/` and `data/card/` so they match the paths configured in `config/settings.py`:

```bash
mkdir -p data/vfdb data/card

# 1. VFDB Set A (nucleotide virulence factor sequences)
curl -L "http://www.mgc.ac.cn/VFs/Down/VFDB_setA_nt.fas.gz" -o data/vfdb/VFDB_setA_nt.fas.gz
gunzip -f data/vfdb/VFDB_setA_nt.fas.gz
# -> expected file: data/vfdb/VFDB_setA_nt.fas

# 2. CARD (protein homolog nucleotide sequences)
curl -L "https://card.mcmaster.ca/latest/data" -o data/card/card-data.tar.bz2
tar -xjf data/card/card-data.tar.bz2 -C data/card nucleotide_fasta_protein_homolog_model.fasta
rm -f data/card/card-data.tar.bz2
# -> expected file: data/card/nucleotide_fasta_protein_homolog_model.fasta

# 3. CARD Antibiotic Resistance Ontology (ARO) for drug-class & mechanism decoding
curl -L "https://raw.githubusercontent.com/arpcard/aro/master/aro.owl" -o data/card/aro.owl
# -> expected file: data/card/aro.owl
```

Now load the downloaded references into the SQLite database (`data/nanopore_pipeline.db`):

```bash
python -m nanopore_pipeline.db.seed_references --reset
```

The command prints the loaded record counts for `VFDB` and `CARD` (parsed `VFCxxxx` categories and `ARO` drug classes). Local BLAST indexes (`.blastdb.*`) are created automatically on first alignment.

> **Upstream updates vs. thesis snapshot:** The URLs above fetch the current upstream releases from VFDB, CARD, and the ARO GitHub repository. Exact record counts will therefore reflect the latest release rather than the frozen 30 October 2026 thesis evaluation snapshot (`4,891` VFDB and `6,059` CARD entries).

### Optional: Sample Datasets Used in the Thesis

To test the application locally on real Oxford Nanopore reads without searching for files:
- **In the Web UI (ENA Import page):** enter public ENA run accession **`DRR198813`** (*E. coli* O157:H7 str. Sakai, MinION) or **`ERR16664341`** (*S. aureus*, GridION).
- **Direct download from ENA Portal API / NCBI:**
  ```bash
  # Real S. aureus ONT reads (ERR16664341) or E. coli Sakai ONT reads (DRR198813)
  curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR16664341&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes"
  ```
- **Reference genomes (T1 and T4):** *E. coli* O157:H7 str. Sakai (`BA000007.3`, `AB011548.2`, `AB011549.2`) and *S. aureus* MRSA252 (`NC_002952.2`) from NCBI RefSeq/GenBank, documented in full in [docs/DATA_PROVENANCE.md](docs/DATA_PROVENANCE.md).

---

## Step 4: Start the Server & Open the Web Interface

Either run the one-command launcher:

```bash
./run_local.sh
```

or start the backend directly inside the activated `.venv`:

```bash
python main.py
```

Then open **http://localhost:8000** in your browser.

1. Check the **System Status** banner in the top bar (or visit `http://localhost:8000/api/health`): it confirms the SQLite database connection, loaded VFDB/CARD record counts, and detected versions of `blastn`, `flye`, and `unicycler`.
2. Interactive API documentation (Swagger UI) is served at `http://localhost:8000/docs` (see also [docs/API_CONTRACT.md](docs/API_CONTRACT.md)).

### Development mode & configuration overrides

For live frontend hot-reloading, keep `python main.py` running in one terminal and start Vite in another (`http://localhost:5173`, proxying `/api` to `:8000`):

```bash
cd frontend
npm run dev
```

The backend binds to `0.0.0.0:8000` (`API_HOST` and `API_PORT` in `config/settings.py`) with no authentication and is intended for local/single-lab use. Optional environment overrides:

- `NANOPORE_DB_URL` (default: `sqlite:///data/nanopore_pipeline.db`)
- `NANOPORE_MAX_UPLOAD_BYTES` (default: `64 GiB`)
- `NANOPORE_ENA_MAX_DOWNLOAD_BYTES` (default: `64 GiB`)
- `NANOPORE_DISK_FREE_RESERVE_BYTES` (default: `5 GiB`)
- `NANOPORE_ENA_ALLOWED_PLATFORMS` (default: `OXFORD_NANOPORE`)
- `NANOPORE_ENA_ALLOWED_FILE_HOSTS` (default: `ftp.sra.ebi.ac.uk`)
- `NANOPORE_LOG_LEVEL` (default: `INFO`)

All biological/alignment/assembly thresholds are defined in `config/settings.py`.

---

## Step 5: Step-by-Step Guide to Using the Web Application

1. **Add sequencing data (Upload page):**
   - **Local file:** Upload a `.fasta`, `.fa`, `.fna`, `.fastq`, `.fq` (or `.gz`-compressed) file. Format is detected from sequence content rather than filename extension.
   - **Public ENA import:** Enter an Oxford Nanopore ENA run accession (for example `DRR198813` or `ERR16664341`). By default only public `OXFORD_NANOPORE` runs with a single FASTQ file and declared byte size + MD5 checksum are imported; both are verified before sample registration.
2. **Step 1 — Read statistics:**
   - Click to compute read count, total bases, min/mean/median/max read length, N50, GC%, quality statistics (when FASTQ quality scores are present), and read-length breakdown.
3. **Step 2 — Optional de novo assembly:**
   - Choose `none` (align reads/contigs directly), `flye`, `unicycler`, or `auto`.
   - In `auto` mode, enter the expected bacterial genome size (bp). The pipeline computes filtered coverage ($C = \sum_{\ell_i \ge 1000} \ell_i / G$) using only reads $\ge 1{,}000\text{ bp}$ and selects `none` ($< 8\times$), `flye` ($8\times$ to $< 25\times$), or `unicycler` ($\ge 25\times$). Both assemblers receive the same $\ge 1{,}000\text{ bp}$ filtered reads; provisional thresholds and rationale are recorded with every decision.
4. **Step 3 — Alignment & report generation (or "Run all"):**
   - Select databases (`VFDB`, `CARD`, or both), minimum identity (default `70%`), minimum reference-gene coverage (default `60%`), optional BLAST word size (default `7`; thesis complete-genome/recovery benchmarks used `11`), and an optional result-sample name.
   - Each completed workflow creates a new immutable result sample so prior runs are never overwritten. (In-progress staged workflow state is held in server memory.)
5. **Inspect & compare results:**
   - **Composite score panel:** Displays the 0–100 score (`Critical`, `High`, `Medium`, `Low`), category/drug-class point breakdown, and automatic **interpretation limits** (for example, that homology does not prove gene expression or phenotypic resistance, and point-mutation resistance is not called).
   - **Category bar chart & alignment table:** Shows distinct genes per VFDB category and CARD drug class, plus per-hit identity, gene coverage, e-value, bit score, and locus coordinates (`reads_per_kb_per_gb` abundance for raw reads; gene presence only for assemblies/references).
   - **Download & compare:** Export standalone HTML/JSON reports, or tick two samples in the sidebar to compare functional profiles (abundance comparisons are automatically suppressed if either input is assembled).

---

## Step 6: Tests & Reproducing Thesis Benchmarks

### Automated test suites

```bash
# Backend tests (no external tools, ENA network access, or databases required;
# 15 tests requiring optional local references/models skip cleanly when absent)
python -m pytest nanopore_pipeline/tests

# Frontend checks
cd frontend
npm test          # Vitest
npm run typecheck # tsc --noEmit
npm run lint      # ESLint
```

### Reproducing thesis tables, figures & pLM experiment

- **Table/figure script map:** See [scripts/thesis/README.md](scripts/thesis/README.md) for the exact mapping from every LaTeX table/figure (`tab:recall`, `tab:cutoff`, `fig:cutoff_scatter`, `tab:abricate_agreement`, `tab:titration_seeds`, composite scores, etc.) to the CLI scripts and commands.
- **Root evaluation drivers:** `run_titration.py`, `run_gene_recovery.py`, `run_assembler_comparison.py`, and `run_abricate_check.py`.
- **Protein language model (pLM) comparison:** Implemented separately under `nanopore_pipeline/plm/`, `run_plm_experiment.py`, `run_plm_round2.py`, and `kaggle/`. It is not imported by the web application and requires the extra packages in `requirements-plm.txt`. The archived pLM outputs and predicted proteins are hosted on Zenodo (`https://doi.org/10.5281/zenodo.24734286`).

---

## Repository Layout

| Path | Content |
|---|---|
| `main.py`, `run_local.sh` | FastAPI server entry point and one-command local launcher |
| `nanopore_pipeline/api/` | REST routes, staged workflow, file upload storage, ENA import |
| `nanopore_pipeline/pipeline/` | Composable 7-step pipeline runner and context |
| `nanopore_pipeline/assembly/` | Flye and Unicycler wrappers, `1,000 bp` shared read filter, `auto` selector |
| `nanopore_pipeline/alignment/` | BLAST+ wrapper, locus de-duplication, abundance calculation |
| `nanopore_pipeline/classifier/`, `reporter/` | Composite risk model and Plotly HTML + JSON report generator |
| `nanopore_pipeline/db/`, `models/` | SQLAlchemy ORM schema and VFDB/CARD/ARO reference seeders |
| `nanopore_pipeline/plm/` | Exploratory protein language model comparison |
| `frontend/` | React + TypeScript web interface |
| `config/settings.py` | Paths, URLs, biological thresholds, and upload limits |
| `scripts/thesis/` | Analysis scripts that generated thesis tables and figures |
| `docs/` | [API contract](docs/API_CONTRACT.md), [data provenance](docs/DATA_PROVENANCE.md), audit and negative-control records |
| `kaggle/` | Kaggle runners for phase-2 evaluation and pLM embeddings |

---

## Licence

MIT. See [LICENSE](LICENSE).
