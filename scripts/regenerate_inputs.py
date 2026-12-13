#!/usr/bin/env python3
"""
Regenerate every sequence input used by this project.

Why this file exists
--------------------
`docs/DATA_PROVENANCE.md` records where each input came from, but until now the
repository shipped no executable way to rebuild any of them. The read files are
too large for git (126-322 MB against GitHub's 100 MB per-file limit), so
reproducibility here means an exact recipe plus a checksum, not the bytes.

Every recipe below was verified against the archived file it claims to produce.
Each dataset carries one of three honest labels:

  REPRODUCED      the recipe was run and the output's sha256 matched
  RECIPE_VERIFIED the recipe provably generates the same read stream, but the
                  archived file is a truncation or a reordering of it, so the
                  bytes differ
  DOWNLOAD        an external accession; the remote copy is authoritative and
                  this script only fetches and checksums it

Usage
-----
    python scripts/regenerate_inputs.py --list
    python scripts/regenerate_inputs.py --verify            # hash what is on disk
    python scripts/regenerate_inputs.py --build T2          # one dataset
    python scripts/regenerate_inputs.py --build all

External tools required for the build steps: badread 0.4.2 (T2, T3),
sra-tools / fasterq-dump (T5, T6), and network access to NCBI and ENA
(T1, T4, T5, T6).
"""

from __future__ import annotations

import argparse
import hashlib
import random
import shutil
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
SAMPLES = PROJECT_ROOT / "data" / "samples"

# ── The manifest ─────────────────────────────────────────────────────────────
# sha256, record count and base count were measured on the archived inputs on
# 2026-12-12. The counts are the ones the thesis reports in its input table.

MANIFEST = {
    "T1": dict(
        filename="ecoli_O157H7_reference.fasta",
        label="DOWNLOAD",
        what="E. coli O157:H7 str. Sakai reference, 3 records",
        sha256="a51e2c3f6d96c7c87991012e7006ba606c2d5a155ac0e47a6ea69cf0eda8d6ba",
        records=3, bases=5_594_605,
        accessions=["BA000007.3", "AB011548.2", "AB011549.2"],
        note="NCBI GenBank: chromosome plus plasmids pOSAK1 and pO157.",
    ),
    "T2": dict(
        filename="ecoli_O157H7_simulated.fasta",
        label="REPRODUCED",
        what="Badread simulation from T1, lower depth",
        sha256="e8b5a83fe9b73ea4154fbb32205d30cfb1958a2b3bc218726068a98ca4b9da04",
        records=8_201, bases=65_503_270,
        badread=dict(quantity="12x", length="8000,6000",
                     error_model="nanopore2023", identity="85,95", seed="42",
                     keep_records=8_201, final_newline=False),
        note=(
            "The archived file is FASTQ content under a .fasta extension. "
            "Verified on 2026-12-12 by regenerating this command at 12x: the "
            "archived file is a BYTE-EXACT PREFIX of the seed-42 stream, "
            "identical over all 132,112,050 of its bytes and differing only in "
            "that it lacks the final newline. The original script requested 50x "
            "but the archived file holds 65,503,270 bp, which is 11.7x of the "
            "5,594,605 bp reference, so that run was cut short rather than "
            "completed. --build T2 reproduces the archive exactly: it runs this "
            "command, keeps the first 8,201 records and drops the trailing newline."
        ),
    ),
    "T3": dict(
        filename="ecoli_O157H7_real_sra.fasta",
        label="REPRODUCED",
        what="Badread simulation from T1, higher depth",
        sha256="d0f150fd415947529cdf9c1196efb84ea81b691fef56557c425e6229888273f8",
        records=16_685, bases=167_838_906,
        badread=dict(quantity="30x", length="10000,8000",
                     error_model="nanopore2018", identity="83,95", seed="99"),
        note=(
            "The filename is misleading and is kept only so existing database "
            "rows stay traceable. This file contains NO SRA data. It was "
            "produced by the fallback branch of the old run_overnight.sh, which "
            "wrote Badread output into the path intended for a DRR198813 "
            "download after that download failed. Note the error model differs "
            "from T2: nanopore2018 here, nanopore2023 for T2. Verified on "
            "2026-12-12 by running this exact command: the output was "
            "BYTE-IDENTICAL to the archived file, 16,685 records and "
            "337,931,102 bytes, sha256 matching the value above."
        ),
    ),
    "T4": dict(
        filename="mrsa_reference.fasta",
        label="DOWNLOAD",
        what="S. aureus MRSA252 reference, plus the GFF3 ground truth",
        sha256="abc19abf4b13562908d32803603591a03287e0c49dbb5aefb36606b300d793b4",
        records=1, bases=2_902_619,
        accessions=["NC_002952.2"],
        companion=dict(
            filename="mrsa_reference.gff",
            sha256="f7cc60513ed395c36ddf55abc74be5b60cf433e45860332d50276ecd3352fd57",
        ),
        note=(
            "NCBI RefSeq. The GFF3 is NCBI annotwriter output and is the only "
            "ground-truth annotation in the project, which is what makes T4 the "
            "sole benchmark with a computable recall."
        ),
    ),
    "T5": dict(
        filename="mrsa_nanopore_sra.fasta",
        label="DOWNLOAD",
        what="Real ONT reads, first 5,000 spots",
        sha256="ac1c10f08da152a010f845f5b21cf35afdf694a59d4ec1ea4b3bbad1d6c69ae1",
        records=5_000, bases=5_771_498,
        accessions=["ERR16664341"],
        fasterq=dict(accession="ERR16664341", spots=5_000),
        note=(
            "ENA run ERR16664341, S. aureus on GridION, study PRJEB108014. The "
            "archived read identifiers run over spots 1 to 5,000, so the subset "
            "is the first 5,000 spots and not a random draw. 5,771,498 bp over a "
            "2,902,619 bp genome is 1.99x, which is why T5 recall measures depth "
            "rather than classifier accuracy."
        ),
    ),
    "T6": dict(
        filename="metagenomic_nanopore_sra.fasta",
        label="RECIPE_VERIFIED",
        what="Synthetic two-organism mixture of real ONT reads",
        sha256="78430ad4b3254b1947b10619ed370eede1dfe1cac159d8dead9372525e310dd9",
        records=5_000, bases=26_031_145,
        accessions=["ERR16664341", "DRR198813"],
        mixture=dict(parts=[("ERR16664341", 2_500), ("DRR198813", 2_500)]),
        note=(
            "Verified composition: exactly the first 2,500 spots of ERR16664341 "
            "and the first 2,500 spots of DRR198813, so the read SET is "
            "deterministic. The two sources are randomly interleaved rather than "
            "concatenated in two blocks, and no shuffle seed was ever recorded, "
            "so the byte order cannot be reproduced. This script rebuilds the "
            "same read set and shuffles it with an explicit seed, which gives a "
            "set-identical but not byte-identical file. The mixture is synthetic "
            "and is a two-organism control, NOT a clinical metagenome: it has no "
            "host or environmental background, no abundance skew and no "
            "uncultured taxa."
        ),
    ),
}


# ── Helpers ──────────────────────────────────────────────────────────────────

def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def count_records(path: Path) -> tuple[int, int]:
    """Records and bases, detecting FASTA or FASTQ from the first character."""
    with open(path) as fh:
        first = fh.readline()[:1]
    records = bases = 0
    with open(path) as fh:
        if first == "@":
            for i, line in enumerate(fh):
                if i % 4 == 0:
                    records += 1
                elif i % 4 == 1:
                    bases += len(line.strip())
        else:
            for line in fh:
                if line.startswith(">"):
                    records += 1
                else:
                    bases += len(line.strip())
    return records, bases


def require(tool: str, hint: str) -> None:
    if shutil.which(tool) is None:
        sys.exit(f"ERROR: {tool} not found on PATH.\n  {hint}")


# ── Build steps ──────────────────────────────────────────────────────────────

def build_badread(key: str, spec: dict) -> Path:
    out = SAMPLES / spec["filename"]
    reference = SAMPLES / MANIFEST["T1"]["filename"]
    if not reference.exists():
        sys.exit(f"ERROR: {key} is simulated from {reference.name}, which is "
                 f"missing. Build T1 first.")
    require("badread", "conda install -c bioconda badread=0.4.2")
    p = spec["badread"]
    cmd = ["badread", "simulate",
           "--reference", str(reference),
           "--quantity", p["quantity"],
           "--length", p["length"],
           "--error_model", p["error_model"],
           "--identity", p["identity"],
           "--seed", p["seed"]]
    print(f"  {' '.join(cmd)}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        result = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        sys.exit(f"ERROR: badread failed:\n{result.stderr[-800:]}")
    if "keep_records" in p:
        truncate_fastq(out, p["keep_records"], p.get("final_newline", True))
    return out


def truncate_fastq(path: Path, keep: int, final_newline: bool) -> None:
    """Keep the first ``keep`` FASTQ records (4 lines each), as the archived run did."""
    with open(path) as fh:
        lines = [line for _, line in zip(range(4 * keep), fh)]
    text = "".join(lines)
    if not final_newline:
        text = text.rstrip("\n")
    path.write_text(text)


def build_fasterq(key: str, spec: dict) -> Path:
    require("fasterq-dump", "conda install -c bioconda sra-tools")
    out = SAMPLES / spec["filename"]
    f = spec["fasterq"]
    tmp = SAMPLES / f"_tmp_{key}"
    tmp.mkdir(parents=True, exist_ok=True)
    cmd = ["fasterq-dump", f["accession"], "--fasta", "--split-spot",
           "-X", str(f["spots"]), "-O", str(tmp), "--temp", str(tmp)]
    print(f"  {' '.join(cmd)}")
    if subprocess.run(cmd).returncode != 0:
        sys.exit(f"ERROR: fasterq-dump failed for {f['accession']}.")
    pieces = sorted(tmp.glob("*.fasta"))
    if not pieces:
        sys.exit(f"ERROR: fasterq-dump produced no FASTA for {f['accession']}.")
    with open(out, "w") as dest:
        for piece in pieces:
            dest.write(piece.read_text())
    shutil.rmtree(tmp, ignore_errors=True)
    return out


def build_mixture(key: str, spec: dict, shuffle_seed: int = 1) -> Path:
    """The T6 mixture: first N spots of each run, interleaved.

    The original interleaving seed was never recorded, so this cannot be
    byte-identical to the archived file. The read set is identical.
    """
    require("fasterq-dump", "conda install -c bioconda sra-tools")
    out = SAMPLES / spec["filename"]
    records: list[str] = []
    for accession, n in spec["mixture"]["parts"]:
        tmp = SAMPLES / f"_tmp_{key}_{accession}"
        tmp.mkdir(parents=True, exist_ok=True)
        cmd = ["fasterq-dump", accession, "--fasta", "--split-spot",
               "-X", str(n), "-O", str(tmp), "--temp", str(tmp)]
        print(f"  {' '.join(cmd)}")
        if subprocess.run(cmd).returncode != 0:
            sys.exit(f"ERROR: fasterq-dump failed for {accession}.")
        for piece in sorted(tmp.glob("*.fasta")):
            current: list[str] = []
            for line in piece.read_text().splitlines():
                if line.startswith(">"):
                    if current:
                        records.append("\n".join(current))
                    current = [line]
                else:
                    current.append(line)
            if current:
                records.append("\n".join(current))
        shutil.rmtree(tmp, ignore_errors=True)
    random.Random(shuffle_seed).shuffle(records)
    out.write_text("\n".join(records) + "\n")
    print(f"  interleaved {len(records)} records with shuffle seed {shuffle_seed}")
    return out


def build_download(key: str, spec: dict) -> None:
    accessions = " ".join(spec["accessions"])
    print(f"  {key} is an external download and is not fetched automatically, "
          f"so that the remote copy stays authoritative.")
    print(f"  Accessions: {accessions}")
    print(f"  Fetch each record from NCBI as FASTA and concatenate them into "
          f"{SAMPLES / spec['filename']}")
    if "companion" in spec:
        print(f"  Also fetch the GFF3 annotation into "
              f"{SAMPLES / spec['companion']['filename']}")
    print(f"  Then re-run with --verify to confirm the sha256.")


# ── Commands ─────────────────────────────────────────────────────────────────

def cmd_list() -> None:
    print(f"{'key':5s} {'label':16s} {'records':>8s} {'bases':>14s}  file")
    print("-" * 78)
    for key, spec in MANIFEST.items():
        print(f"{key:5s} {spec['label']:16s} {spec['records']:>8,} "
              f"{spec['bases']:>14,}  {spec['filename']}")
    print()
    for key, spec in MANIFEST.items():
        print(f"{key}: {spec['what']}")
        if "badread" in spec:
            p = spec["badread"]
            print(f"   badread simulate --quantity {p['quantity']} "
                  f"--length {p['length']} --error_model {p['error_model']} "
                  f"--identity {p['identity']} --seed {p['seed']}")
        if "accessions" in spec:
            print(f"   accessions: {', '.join(spec['accessions'])}")
        print(f"   {spec['note']}")
        print()


def cmd_verify() -> int:
    failures = 0
    for key, spec in MANIFEST.items():
        targets = [(spec["filename"], spec["sha256"])]
        if "companion" in spec:
            targets.append((spec["companion"]["filename"],
                            spec["companion"]["sha256"]))
        for filename, expected in targets:
            path = SAMPLES / filename
            if not path.exists():
                print(f"{key:5s} MISSING    {filename}")
                failures += 1
                continue
            actual = sha256_of(path)
            if actual == expected:
                if path.suffix in (".fasta", ".fastq", ".fa", ".fq"):
                    records, bases = count_records(path)
                    print(f"{key:5s} OK         {filename}  "
                          f"{records:,} records, {bases:,} bp")
                else:
                    print(f"{key:5s} OK         {filename}  "
                          f"{path.stat().st_size:,} bytes")
            else:
                print(f"{key:5s} MISMATCH   {filename}")
                print(f"           expected {expected}")
                print(f"           actual   {actual}")
                failures += 1
    print()
    print("All inputs match the archived checksums." if failures == 0
          else f"{failures} input(s) differ from the archive.")
    return failures


def cmd_build(which: str) -> int:
    keys = list(MANIFEST) if which == "all" else [which]
    for key in keys:
        spec = MANIFEST[key]
        print(f"\n[{key}] {spec['what']}  ({spec['label']})")
        if "badread" in spec:
            out = build_badread(key, spec)
        elif "mixture" in spec:
            out = build_mixture(key, spec)
        elif "fasterq" in spec:
            out = build_fasterq(key, spec)
        else:
            build_download(key, spec)
            continue
        records, bases = count_records(out)
        digest = sha256_of(out)
        print(f"  built {records:,} records, {bases:,} bp")
        if digest == spec["sha256"]:
            print(f"  sha256 MATCHES the archived file")
        else:
            print(f"  sha256 differs from the archived file "
                  f"({spec['label']} explains why)")
            print(f"    archived {spec['sha256']}")
            print(f"    built    {digest}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Regenerate or verify the project's sequence inputs.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--list", action="store_true",
                       help="show every dataset, its recipe and its label")
    group.add_argument("--verify", action="store_true",
                       help="hash the files on disk against the archive")
    group.add_argument("--build", metavar="KEY",
                       choices=list(MANIFEST) + ["all"],
                       help="rebuild one dataset, or all of them")
    args = parser.parse_args()
    if args.list:
        cmd_list()
        return 0
    if args.verify:
        return 1 if cmd_verify() else 0
    return cmd_build(args.build)


if __name__ == "__main__":
    raise SystemExit(main())
