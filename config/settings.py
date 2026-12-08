"""
Central configuration for the Nanopore Pathogenicity Diagnostic Pipeline.
All paths, thresholds, and external tool settings live here.
"""

import os
from pathlib import Path

# ── Project root ──────────────────────────────────────────────────────────────
BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"

# ── Database ──────────────────────────────────────────────────────────────────
DATABASE_URL = os.getenv(
    "NANOPORE_DB_URL",
    f"sqlite:///{BASE_DIR / 'data' / 'nanopore_pipeline.db'}"
)

# ── Reference data paths ─────────────────────────────────────────────────────
VFDB_DIR = DATA_DIR / "vfdb"
CARD_DIR = DATA_DIR / "card"
SAMPLES_DIR = DATA_DIR / "samples"
RESULTS_DIR = DATA_DIR / "results"
ASSEMBLIES_DIR = DATA_DIR / "assemblies"

VFDB_FASTA_URL = "http://www.mgc.ac.cn/VFs/Down/VFDB_setA_nt.fas.gz"
VFDB_PROTEIN_URL = "http://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz"
CARD_DATA_URL = "https://card.mcmaster.ca/latest/data"
ARO_OWL_URL = "https://raw.githubusercontent.com/arpcard/aro/master/aro.owl"

# Local frozen reference releases actually used by the pipeline.
VFDB_FASTA = VFDB_DIR / "VFDB_setA_nt.fas"
CARD_FASTA = CARD_DIR / "nucleotide_fasta_protein_homolog_model.fasta"
CARD_ARO_OWL = CARD_DIR / "aro.owl"

# Provenance of the frozen reference releases, recorded so that every result can
# be traced to a specific database version (see docs/DATA_PROVENANCE.md).
REFERENCE_PROVENANCE = {
    "vfdb": {
        "database": "VFDB (Virulence Factor Database), setA core dataset, nucleotide",
        "file": "VFDB_setA_nt.fas",
        "records": 4595,
        "source_url": VFDB_FASTA_URL,
        "citation": (
            "Liu B, Zheng D, Zhou S, Chen L, Yang J. VFDB 2022: a general classification "
            "scheme for bacterial virulence factors. Nucleic Acids Res. 2022;50(D1):D912-D917."
        ),
        "annotation_source": "Curated VFCxxxx category field in the FASTA header.",
    },
    "card": {
        "database": "CARD (Comprehensive Antibiotic Resistance Database), protein homolog model",
        "file": "nucleotide_fasta_protein_homolog_model.fasta",
        "records": 6052,
        "source_url": CARD_DATA_URL,
        "citation": (
            "Alcock BP, et al. CARD 2023: expanded curation, support for machine learning, "
            "and resistome prediction at the Comprehensive Antibiotic Resistance Database. "
            "Nucleic Acids Res. 2023;51(D1):D690-D699."
        ),
        "annotation_source": (
            "ARO accession in the FASTA header, resolved through the Antibiotic Resistance "
            "Ontology (aro.owl) for drug class and resistance mechanism."
        ),
    },
}

# ── Alignment settings ───────────────────────────────────────────────────────
# Detection thresholds. Two distinct coverage quantities exist and were previously
# conflated (docs/AUDIT_FINDINGS.md F13):
#   subject/gene coverage — fraction of the REFERENCE GENE covered; this is what
#       determines whether a gene is present, and what MIN_GENE_COVERAGE gates.
#   query coverage — fraction of the QUERY covered; near zero by construction when
#       the query is a contig or a whole genome, so it is reported but never gated.
#
# Identity floor: R9.4.1/R10.4 Nanopore raw-read accuracy is ~87-99% depending on
# chemistry and basecaller, and BLAST pident is computed over aligned columns only.
# A 70% floor therefore sits well below the error profile of even legacy chemistry
# while still excluding cross-family spurious matches; it is deliberately permissive
# because gene coverage, not identity alone, carries the specificity here.
BLAST_EVALUE = 1e-10
BLAST_MIN_IDENTITY = 70.0       # percent identity over aligned columns
BLAST_MIN_GENE_COVERAGE = 60.0  # percent of the reference gene covered
# Retained under the old name for backwards compatibility with existing callers;
# semantics are now explicitly reference-gene coverage.
BLAST_MIN_COVERAGE = BLAST_MIN_GENE_COVERAGE
# Locus de-duplication: two alignments on the same query overlapping by at least
# this fraction of the shorter alignment are competing annotations of one locus.
LOCUS_OVERLAP_FRACTION = 0.5
# Maximum database subjects retained per query. A whole genome or assembly matches
# hundreds of distinct VFDB/CARD genes, so the previous value of 5 truncated gene
# content before any filtering ran (docs/AUDIT_FINDINGS.md F14). Note that
# -max_target_seqs is applied during the search and does NOT return the N
# best-scoring subjects (Shah N et al., 2019, Bioinformatics 35:1613-1614), so it
# is set generously rather than used as a ranking filter.
BLAST_MAX_TARGET_SEQS = 5000
BLAST_NUM_THREADS = os.cpu_count() or 4
BLAST_OUTFMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

DIAMOND_EVALUE = 1e-10
DIAMOND_MIN_IDENTITY = 70.0
DIAMOND_MIN_COVERAGE = 50.0
DIAMOND_BLOCK_SIZE = 2.0
DIAMOND_INDEX_CHUNKS = 4

# ── Nanopore-specific parameters ─────────────────────────────────────────────
NANOPORE_MIN_READ_LENGTH = 200
# Word size tuned for ~10% Nanopore error rate
BLAST_WORD_SIZE = 7
BLAST_REWARD = 1
BLAST_PENALTY = -1
BLAST_GAPOPEN = 2
BLAST_GAPEXTEND = 1

# ── Assembly settings ─────────────────────────────────────────────────────────
# Flye assembler parameters (tuned for Nanopore metagenomics)
FLYE_GENOME_SIZE = "5m"                # 5 megabases (typical bacterial genome)
FLYE_MIN_OVERLAP = 1000                # Minimum overlap between reads (bp)
FLYE_ITERATIONS = 1                    # Polishing iterations (balance speed/quality)
FLYE_THREADS = os.cpu_count() or 4
FLYE_META_MODE = True                  # Critical for metagenomics (multiple strains)
ASSEMBLY_MIN_READ_LENGTH = 1000        # Shared by every assembler so they see identical reads
FLYE_MIN_READ_LENGTH = ASSEMBLY_MIN_READ_LENGTH  # Filter short reads before assembly
# Options a website user may change for one manual assembly (staged workflow only).
# The defaults above are the configuration used in the thesis evaluation; every option
# below defaults to it, so a run that changes nothing reproduces that configuration.
FLYE_READ_TYPE = "nano-raw"            # ONT reads, pre-Guppy5 basecalling (<20 % error)
FLYE_READ_TYPES = ("nano-raw", "nano-hq", "nano-corr")
# Flye itself accepts --min-overlap only from 1000 to 10000 bp, and its automatic choice
# (read N90 rounded to 1000) is clamped to the same range (Flye 2.9.5 configurator.py).
FLYE_MIN_OVERLAP_RANGE = (1000, 10000)
FLYE_ITERATIONS_RANGE = (0, 10)        # Flye's own accepted range for --iterations
ASSEMBLY_READ_LENGTH_CHOICES = (500, 1000, 2000, 5000)
# Automatic assembler selection (assembler="auto", see assembly/selector.py).
# Set from the real-read titration (run_titration.py, Sakai DRR198813, one strain; gene recall
# vs VFDB/CARD truth): raw reads are best up to ~5x (94% vs Flye 83%), Flye is best from 8x to
# 20x (98.6% at 12x/20x vs Unicycler 81%/94.5%), and at 30x Unicycler equals Flye (99.0%) and
# is ~4x faster. The lower cut-off comes from the range 5x-8x repeated with three random seeds,
# and the upper one is placed between the tested levels (no data at 25x). Both should be
# re-checked on other strains/read chemistries.
AUTO_MIN_ASSEMBLY_COVERAGE = 8.0       # below this, align raw reads instead of assembling (Flye above raw reads from 7x in 3 seeds, 8x chosen)
AUTO_UNICYCLER_MIN_COVERAGE = 25.0     # at or above this Unicycler, between the two Flye (tested 20x vs 30x)
# Shown with every automatic decision (API, website, report) so the cut-offs are never
# presented as validated. Keep in step with the comment above.
AUTO_THRESHOLD_BASIS = (
    "Provisional research thresholds. Set from real-read coverage titrations of one "
    "E. coli O157:H7 Sakai run (DRR198813): the lower cut-off from three random seeds between "
    "5x and 8x, the upper cut-off placed between the tested levels 20x and 30x (one seed). "
    "Not validated on other species, read chemistries or clinical samples, and not a clinical decision."
)
# Accepted genome size for automatic selection on a single isolate. A plausibility check
# against typing errors (e.g. 5 bp or 5 Gb), not a biological limit: it spans small
# clinical bacteria (Mycoplasma ~0.6 Mb) to large microbial genomes (~15 Mb).
AUTO_GENOME_SIZE_MIN_BP = 100_000
AUTO_GENOME_SIZE_MAX_BP = 20_000_000
FLYE_TIMEOUT = 3600                    # Assembly timeout in seconds (1 hour)

# ── Pathogenicity classification categories ──────────────────────────────────
VF_CATEGORIES = {
    "Adherence": ["adherence", "adhesin", "pilus", "fimbriae", "attachment", "binding"],
    "Motility": ["flagell", "motility", "chemotaxis", "type iv pil"],
    "Exotoxin": ["exotoxin", "toxin", "hemolysin", "cytolysin", "leukocidin", "enterotoxin"],
    "Endotoxin": ["endotoxin", "lipopolysaccharide", "lps", "lipid a"],
    "Secretion System": [
        "type i secretion", "type ii secretion", "type iii secretion",
        "type iv secretion", "type v secretion", "type vi secretion",
        "t1ss", "t2ss", "t3ss", "t4ss", "t5ss", "t6ss",
        "secretion system",
    ],
    "Iron Uptake": ["siderophore", "iron", "heme", "ferric", "yersiniabactin", "aerobactin"],
    "Immune Evasion": ["capsule", "immune evasion", "serum resistance", "complement"],
    "Biofilm": ["biofilm", "quorum sensing", "autoinducer"],
    "Invasion": ["invasion", "invasin", "internalin"],
    "Regulation": ["regulator", "two-component", "transcriptional activator"],
}

AMR_CATEGORIES = {
    "Beta-Lactam Resistance": ["beta-lactam", "oxa", "tem", "shv", "ctx-m", "ndm", "kpc", "vim", "imp"],
    "Aminoglycoside Resistance": ["aminoglycoside", "aac", "ant", "aph", "tetracycline", "tet("],
    "Fluoroquinolone Resistance": ["fluoroquinolone", "qnr", "gyrase", "topoisomerase"],
    "Macrolide Resistance": ["macrolide", "erm", "mef"],
    "Glycopeptide Resistance": ["vancomycin", "glycopeptide", "van"],
    "Sulfonamide Resistance": ["sulfonamide", "sul1", "sul2"],
    "Efflux Pump": ["efflux", "mex", "acr", "tolc"],
}

# ── Category difficulty (bioinformatic detectability) ────────────────────────
# Based on gene size, copy number, and mutation-level changes.
# Easy   = large genes or multi-gene clusters (hard to miss)
# Medium = moderately sized, identifiable with standard thresholds
# Hard   = single-point mutations, small genes, or high sequence variability
CATEGORY_DIFFICULTY: dict[str, str] = {
    # VF categories
    "Exotoxin":           "Easy",    # large toxin genes (hla, lukF, sea, seb)
    "Motility":           "Easy",    # flagella = 7+ genes in one cluster
    "Secretion System":   "Easy",    # multi-gene T3SS / T6SS complexes
    "Adherence":          "Medium",  # adhesins vary in size
    "Biofilm":            "Medium",  # quorum sensing genes moderate size
    "Iron Uptake":        "Medium",  # siderophore biosynthesis clusters
    "Endotoxin":          "Medium",  # LPS genes, moderate
    "Invasion":           "Medium",  # invasins, moderate
    "Immune Evasion":     "Hard",    # capsule genes, high variability
    "Regulation":         "Hard",    # small regulator genes
    # AMR categories
    "Beta-Lactam Resistance":       "Easy",    # mecA, blaZ — large, well conserved
    "Efflux Pump":                  "Easy",    # large multi-drug efflux operons
    "Macrolide Resistance":         "Medium",  # erm genes, moderate
    "Glycopeptide Resistance":      "Medium",  # van cluster, moderate
    "Sulfonamide Resistance":       "Medium",  # sul genes, moderate
    "Aminoglycoside Resistance":    "Hard",    # aac/aph + tet — single mutations / limited DB coverage
    "Fluoroquinolone Resistance":   "Hard",    # point mutations in gyrA/parC
}

# TPM_SCALING_FACTOR was removed with TPM itself (docs/AUDIT_FINDINGS.md F9):
# TPM is defined for RNA-seq transcript pools, not DNA read counts. Abundance is
# now reads per kb of reference gene per Gb sequenced, computed in
# alignment/hit_filtering.py, which needs no per-sample scaling constant.

# ── Input storage limits (website upload and ENA import) ─────────────────────
# Read files are written to SAMPLES_DIR and stay there, so every upload or import
# consumes server disk. The limits below replace an earlier fixed 500 MB cap that
# had no stated basis and rejected ordinary Nanopore runs: the project's own D1
# run (ENA DRR198813, one MinION run of one isolate) is 8,087,181,406 bytes as
# gzipped FASTQ, about 1.03 bytes per sequenced base. A full MinION/GridION flow
# cell (tens of Gb) therefore needs tens of GB. The default per-file limit of
# 64 GiB admits such a run; larger PromethION runs need the environment override.
# These are storage limits only: analysis time on very large inputs is a separate
# matter (read statistics on the 8.1 GB D1 file took 445 s with 68 MB peak memory).
def _env_bytes(name: str, default: int) -> int:
    value = os.getenv(name)
    if value is None or value.strip() == "":
        return default
    parsed = int(value)
    if parsed <= 0:
        raise ValueError(f"{name} must be a positive number of bytes, got {value!r}")
    return parsed


GIB = 1024 ** 3
MAX_UPLOAD_BYTES = _env_bytes("NANOPORE_MAX_UPLOAD_BYTES", 64 * GIB)
ENA_MAX_DOWNLOAD_BYTES = _env_bytes("NANOPORE_ENA_MAX_DOWNLOAD_BYTES", 64 * GIB)
# Free space that must remain on the samples disk after a file is written, so an
# upload cannot fill the disk the database, results and assemblies also live on.
DISK_FREE_RESERVE_BYTES = _env_bytes("NANOPORE_DISK_FREE_RESERVE_BYTES", 5 * GIB)

# ── ENA import (public reads by run accession) ────────────────────────────────
# Only these fixed official endpoints are contacted. A user may paste an ENA browser
# link, but the link is parsed for the run accession and never requested itself.
ENA_PORTAL_FILEREPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_BROWSER_HOST = "www.ebi.ac.uk"
# Hosts the read files may be downloaded from, including after redirects. ENA's
# filereport lists fastq_ftp paths on ftp.sra.ebi.ac.uk, which also serves HTTPS.
ENA_ALLOWED_FILE_HOSTS = tuple(
    h.strip().lower()
    for h in os.getenv("NANOPORE_ENA_ALLOWED_FILE_HOSTS", "ftp.sra.ebi.ac.uk").split(",")
    if h.strip()
)
# The pipeline's thresholds were set for Nanopore reads, so other platforms are
# refused unless explicitly allowed (comma-separated ENA instrument_platform values).
ENA_ALLOWED_PLATFORMS = tuple(
    p.strip().upper()
    for p in os.getenv("NANOPORE_ENA_ALLOWED_PLATFORMS", "OXFORD_NANOPORE").split(",")
    if p.strip()
)
ENA_MAX_REDIRECTS = 3
ENA_METADATA_TIMEOUT_S = 30.0
ENA_DOWNLOAD_READ_TIMEOUT_S = 120.0     # per network read, not for the whole file
ENA_IMPORTS_SUBDIR = "ena"              # imported runs go to SAMPLES_DIR / "ena"

# ── Logging ───────────────────────────────────────────────────────────────────
LOG_LEVEL = os.getenv("NANOPORE_LOG_LEVEL", "INFO")
LOG_FORMAT = "%(asctime)s | %(name)-30s | %(levelname)-8s | %(message)s"
LOG_FILE = BASE_DIR / "pipeline.log"

# ── API ───────────────────────────────────────────────────────────────────────
API_HOST = "0.0.0.0"
API_PORT = 8000
