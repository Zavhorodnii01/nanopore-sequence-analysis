#!/usr/bin/env python3
"""Isolated Kaggle second-phase evaluation; no local bioinformatics workloads.

The default entry point refuses to run outside /kaggle. --worker is internal.
Every result belongs to this run and never overwrites the read-only inputs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import subprocess
import sys
import tarfile
import time
import traceback
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, default=str) + "\n")
    tmp.replace(path)


def command(args, *, cwd=None, env=None, timeout=7200):
    print("COMMAND", json.dumps(list(map(str, args))), flush=True)
    subprocess.run(list(map(str, args)), cwd=cwd, env=env, check=True, timeout=timeout)


def safe_extract(archive, target):
    target = Path(target).resolve()
    with tarfile.open(archive) as tar:
        for m in tar.getmembers():
            resolved = (target / m.name).resolve()
            if not resolved.is_relative_to(target) or m.issym() or m.islnk():
                raise ValueError(f"Unsafe archive member: {m.name}")
        tar.extractall(target, filter="data")


def prepare_runtime_references(project, out):
    """Adapt file serialization only; retain official originals in evidence."""
    report = {"vfdb_header_encoding": [], "aro_serialization": {}}
    for p in sorted((project / "data/vfdb").glob("*.fas")):
        raw = p.read_bytes()
        lines, converted = [], 0
        before = hashlib.sha256()
        after = hashlib.sha256()
        for line in raw.splitlines(keepends=True):
            if line.startswith(b">"):
                try:
                    line.decode("utf-8")
                except UnicodeDecodeError:
                    line = line.decode("latin-1").encode("utf-8")
                    converted += 1
            else:
                line.decode("ascii")  # Never reinterpret nucleotide/protein bytes.
                before.update(line)
                after.update(line)
            lines.append(line)
        normalized = b"".join(lines)
        p.write_bytes(normalized)
        assert before.digest() == after.digest()
        report["vfdb_header_encoding"].append({"file": str(p.relative_to(project)), "official_sha256": hashlib.sha256(raw).hexdigest(),
                    "runtime_sha256": digest(p), "headers_latin1_to_utf8": converted,
                    "sequence_lines_sha256": before.hexdigest(), "sequence_bytes_unchanged": True})
    source = project / "data/card/aro.owl"
    tree = ET.parse(source)
    rdf = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
    owl = "{http://www.w3.org/2002/07/owl#}"
    rdfs = "{http://www.w3.org/2000/01/rdf-schema#}"
    obo = "{http://purl.obolibrary.org/obo/}"
    if tree.getroot().tag == rdf + "RDF":
        ET.register_namespace("", owl[1:-1])
        root = ET.Element(owl + "Ontology")
        counts = {"labels": 0, "definitions": 0, "parents": 0, "restrictions": 0,
                  "parser_aro_parents": 0, "parser_aro_restrictions": 0}
        unsupported = []
        for node in tree.getroot():
            iri = node.get(rdf + "about", "")
            if not re.search(r"ARO_\d+$", iri):
                continue
            for tag, prop, key in ((rdfs + "label", rdfs[1:-1] + "label", "labels"),
                                   (obo + "IAO_0000115", obo[1:-1] + "IAO_0000115", "definitions")):
                for literal in node.findall(tag):
                    ax = ET.SubElement(root, owl + "AnnotationAssertion")
                    ET.SubElement(ax, owl + "AnnotationProperty", IRI=prop)
                    ET.SubElement(ax, owl + "IRI").text = iri
                    ET.SubElement(ax, owl + "Literal").text = literal.text
                    counts[key] += 1
            if node.tag != owl + "Class":
                continue
            for sub in node.findall(rdfs + "subClassOf"):
                parent = sub.get(rdf + "resource")
                if parent:
                    ax = ET.SubElement(root, owl + "SubClassOf")
                    ET.SubElement(ax, owl + "Class", IRI=iri)
                    ET.SubElement(ax, owl + "Class", IRI=parent)
                    counts["parents"] += 1
                    counts["parser_aro_parents"] += int(bool(re.search(r"ARO_\d+$", parent)))
                    continue
                rest = sub.find(owl + "Restriction")
                prop = rest.find(owl + "onProperty") if rest is not None else None
                filler = rest.find(owl + "someValuesFrom") if rest is not None else None
                mode = "ObjectSomeValuesFrom"
                if filler is None and rest is not None:
                    filler = rest.find(owl + "allValuesFrom")
                    mode = "ObjectAllValuesFrom"
                if prop is None or filler is None or not prop.get(rdf + "resource") or not filler.get(rdf + "resource"):
                    unsupported.append(iri)
                    continue
                ax = ET.SubElement(root, owl + "SubClassOf")
                ET.SubElement(ax, owl + "Class", IRI=iri)
                target = ET.SubElement(ax, owl + mode)
                ET.SubElement(target, owl + "ObjectProperty", IRI=prop.get(rdf + "resource"))
                ET.SubElement(target, owl + "Class", IRI=filler.get(rdf + "resource"))
                counts["restrictions"] += 1
                counts["parser_aro_restrictions"] += int(bool(re.search(r"ARO_\d+$", prop.get(rdf + "resource"))) and bool(re.search(r"ARO_\d+$", filler.get(rdf + "resource"))))
        if unsupported or counts["labels"] < 1000 or counts["restrictions"] == 0:
            raise RuntimeError(f"Incomplete RDF/XML projection: {counts}, unsupported={unsupported[:10]}")
        ET.indent(root)
        dest = source.with_name("aro.pipeline.owl")
        dest.write_text(ET.tostring(root, encoding="unicode").replace(" />", "/>"), encoding="utf-8")
        report["aro_serialization"] = {"method": "RDF/XML to OWL2/XML projection of all ARO labels, definitions, named subclass edges and quantified restrictions consumed by existing parser",
             "official_sha256": digest(source), "runtime_sha256": digest(dest), "counts": counts,
             "unsupported_subclass_axioms": unsupported, "official_file_retained": str(source), "runtime_file": str(dest),
             "existing_parser_scope": "All projected triples retained; existing ARO-only parser ignores external RO/BFO relation IRIs and external parent IRIs, as on the historical snapshot."}
    else:
        dest = source
        report["aro_serialization"] = {"method": "Already OWL2/XML", "runtime_sha256": digest(dest)}
    write_json(out / "runtime_reference_adaptations.json", report)
    return dest


def configure_worker(project, out):
    os.chdir(project)
    sys.path.insert(0, str(project))
    from config import settings
    settings.BLAST_NUM_THREADS = int(os.environ.get("PHASE2_THREADS", "4"))
    return settings


def seed(settings):
    from nanopore_pipeline.db.seed_references import seed_card, seed_vfdb
    from nanopore_pipeline.db.session import Database
    from nanopore_pipeline.alignment.wrapper import AlignmentWrapper
    db = Database(settings.DATABASE_URL)
    from nanopore_pipeline.db.reference_parsers import AROOntology
    ontology = AROOntology.from_owl(settings.CARD_ARO_OWL)
    if len(ontology.labels) < 1000 or not ontology.parents or not ontology.restrictions:
        raise RuntimeError("Ontology parser returned an empty/incomplete reference")
    for accession, label in (("ARO:3000873", "TEM-1"), ("ARO:3000617", "mecA")):
        if ontology.label(accession) != label:
            raise RuntimeError(f"Ontology sanity mismatch for {accession}: {ontology.label(accession)}")
    stats = {"vfdb": seed_vfdb(db, settings.VFDB_FASTA),
             "card": seed_card(db, settings.CARD_FASTA, settings.CARD_ARO_OWL)}
    aligner = AlignmentWrapper(db)
    aligner.ensure_blast_db(Path(str(settings.VFDB_FASTA) + ".blastdb"))
    aligner.ensure_blast_db(Path(str(settings.CARD_FASTA) + ".blastdb"))
    db.engine.dispose()
    stats["ontology"] = {"labels": len(ontology.labels), "parents": sum(map(len, ontology.parents.values())),
                         "restrictions": sum(map(len, ontology.restrictions.values()))}
    return stats


def baseline(settings, out):
    from nanopore_pipeline.pipeline_runner import PipelineRunner
    from nanopore_pipeline.pipeline.config import PipelineConfig, Stage
    from nanopore_pipeline.reporter.visualisation import PathogenicityReporter
    from nanopore_pipeline.models.database import Sample
    samples = settings.SAMPLES_DIR
    tests = [
        ("test1_perfect_reference", "T1 E. coli Sakai reference BA000007.3 + plasmids", samples / "ecoli_O157H7_reference.fasta", "none", 11),
        ("test2_simulated_nanopore", "T2 Badread simulated E. coli reads", samples / "ecoli_O157H7_simulated.fasta", "unicycler", 7),
        ("test3_real_sra", "T3 second Badread simulation; historical filename is misleading", samples / "ecoli_O157H7_real_sra.fasta", "unicycler", 7),
        ("test4_mrsa_reference", "T4 S. aureus MRSA252 NC_002952.2 reference", samples / "mrsa_reference.fasta", "none", 11),
        ("test5_mrsa_nanopore", "T5 real ONT S. aureus ERR16664341, 5000-read subset, about 2x", samples / "mrsa_nanopore_sra.fasta", "unicycler", 7),
        ("test6_metagenomic", "T6 synthetic mixture of ERR16664341 and DRR198813 real reads", samples / "metagenomic_nanopore_sra.fasta", "unicycler", 7),
        ("test7_real_sakai_30x", "T7 real same-strain Sakai DRR198813 frozen 30x subset", settings.DATA_DIR / "titration/sakai_real/reads/cov30x.fasta", "unicycler", 7),
    ]
    for name in ("bsubtilis_168", "llactis_MG1363", "pputida_KT2440", "ccrescentus_CB15"):
        tests.append((f"test8_background_{name}", f"T8 background reference {name}; determinants are not automatically false positives", settings.DATA_DIR / "plm/negative_genomes" / f"{name}.fasta", "none", 11))
    runner = PipelineRunner()
    reporter = PathogenicityReporter(settings.RESULTS_DIR)
    rows = []
    for name, label, fasta, assembler, word in tests:
        row = {"sample": name, "label": label, "input": str(fasta), "input_sha256": digest(fasta) if fasta.exists() else None,
               "requested_assembler": assembler, "word_size": word, "started_at": utc(), "status": "running"}
        t0 = time.monotonic()
        try:
            result = runner.run(PipelineConfig(sample_name=name, fasta_path=fasta, description=label,
                                 assembler=assembler, word_size=word, stop_after=Stage.CLASSIFY))
            c = runner.classifier.classify_sample(result.sample_id)
            # The legacy ReportingStep fails to pass the sample's risk into the gauge.
            # Render the real assessment explicitly and export even negative results.
            reporter.plot_risk_dashboard(c.profiles, name, risk=c.risk)
            if c.profiles:
                reporter.plot_category_bar(c.profiles, name, abundance_interpretable=c.input_kind == "reads")
            with runner.database.session() as session:
                sample = session.get(Sample, result.sample_id)
                row["assembly_status"] = sample.assembly_status
                row["alignment_input"] = sample.assembly_path or str(fasta)
                sample.provenance = {"phase": 2, "description": label, "input_sha256": row["input_sha256"]}
                session.commit()
            row.update(status="completed", sample_id=result.sample_id, vf_hits=result.vf_hits, amr_hits=result.amr_hits,
                       unique_genes=result.total_unique_genes, classification=c.as_dict(),
                       read_statistics={"reads": result.fasta_stats.total_reads, "bases": result.fasta_stats.total_bases,
                                        "n50": result.fasta_stats.n50})
            from nanopore_pipeline.models.database import AlignmentHit
            with runner.database.session() as session:
                hits = session.query(AlignmentHit).filter_by(sample_id=result.sample_id).all()
                for kind in ("VF", "AMR"):
                    selected = [h for h in hits if h.hit_type == kind]
                    if selected:
                        reporter.plot_alignment_quality([{"pident": h.percent_identity, "bitscore": h.bitscore} for h in selected], name, kind)
            write_json(settings.RESULTS_DIR / f"{name}_classification.json", {"phase": 2, "label": label, **c.as_dict()})
            if name == "test4_mrsa_reference":
                from nanopore_pipeline.utils.gff_parser import GFFGroundTruth
                from nanopore_pipeline.classifier.ground_truth_evaluator import GroundTruthEvaluator
                truth = GFFGroundTruth().build(samples / "mrsa_reference.gff", settings.VF_CATEGORIES, settings.AMR_CATEGORIES)
                evaluation = GroundTruthEvaluator().evaluate(truth, result.profiles, name)
                (settings.RESULTS_DIR / "t4_gff_evaluation.txt").write_text(evaluation.summary_table() + "\n" + evaluation.detailed_error_table())
                row["gff_evaluation_note"] = "GFF keyword-derived proxy; not independent clinically validated ground truth"
        except Exception:
            row.update(status="failed", error=traceback.format_exc())
            traceback.print_exc()
        row.update(finished_at=utc(), seconds=round(time.monotonic()-t0, 2))
        rows.append(row)
        write_json(out / "baseline.json", rows)
        table = []
        for r in rows:
            risk = r.get("classification", {})
            table.append("<tr>" + "".join(f"<td>{html.escape(str(v))}</td>" for v in
                (r["sample"], r["label"], r["status"], r.get("assembly_status", ""), r["word_size"],
                 r.get("vf_hits", ""), r.get("amr_hits", ""), r.get("unique_genes", ""),
                 risk.get("risk_level", ""), risk.get("risk_score", ""))) + "</tr>")
        (settings.RESULTS_DIR / "phase2_baseline_summary.html").write_text(
            "<!doctype html><meta charset='utf-8'><title>Nanopore phase-two baseline</title>"
            "<style>body{font:15px system-ui;margin:30px}td,th{border:1px solid #ccc;padding:8px}table{border-collapse:collapse}</style>"
            "<h1>Second evaluation phase</h1><p>Historical thesis retained. Homology calls and heuristic risk do not establish clinical pathogenicity. "
            "T3 is simulated; T6 is a synthetic mixture; T8 background determinants are not automatically false positives.</p>"
            "<table><tr><th>Sample</th><th>Provenance</th><th>Status</th><th>Assembly status</th><th>Word size</th>"
            "<th>VF hits</th><th>AMR hits</th><th>Unique genes</th><th>Sample risk</th><th>Risk score</th></tr>"
            + "".join(table) + "</table><p>Full evidence: baseline.json and individual classification JSON.</p>", encoding="utf-8")
    if any(r["status"] != "completed" for r in rows):
        raise RuntimeError("One or more baseline samples failed; see baseline.json")


def titration(settings, out, dataset):
    """Re-evaluate exact frozen subsets without downloading or changing reads."""
    from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
    from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
    from nanopore_pipeline.pipeline_runner import PipelineRunner
    from nanopore_pipeline.utils.sequence_io import compute_stats, parse_sequences
    from run_assembler_comparison import run_quast
    from run_gene_recovery import detected_genes, score
    frozen = settings.DATA_DIR / "titration" / dataset / "reads"
    inputs = sorted(frozen.glob("cov*x.fasta"), key=lambda p: float(p.stem[3:-1]))
    if not inputs:
        raise FileNotFoundError(f"No frozen titration subsets in {frozen}")
    output = settings.DATA_DIR / "titration_phase2" / dataset
    output.mkdir(parents=True, exist_ok=True)
    work_db = output / "titration_ws11.db"
    shutil.copyfile(settings.DATA_DIR / "reference_only.db", work_db)
    runner = PipelineRunner(db=f"sqlite:///{work_db}")
    ref = settings.SAMPLES_DIR / "ecoli_O157H7_reference.fasta"
    genome_size = sum(r.length for r in parse_sequences(ref))
    truth = detected_genes(runner, "truth", ref, 11)
    threads = int(os.environ.get("PHASE2_THREADS", "4"))
    assemblers = {"unicycler": UnicyclerAssembler(mode="normal", threads=threads),
                  "flye": FlyeAssembler(threads=threads, meta_mode=False, genome_size=f"{genome_size/1e6:.1f}m")}
    rows = []
    for reads in inputs:
        cov = float(reads.stem[3:-1])
        stats = compute_stats(reads)
        for arm in ("reads", "unicycler", "flye"):
            row = {"dataset": dataset, "coverage": cov, "seed": 1, "arm": arm, "word_size": 11,
                   "input_sha256": digest(reads), "actual_coverage": stats.total_bases/genome_size,
                   "reads": stats.total_reads, "success": False, "started_at": utc()}
            try:
                fasta = reads
                if arm != "reads":
                    start = time.monotonic()
                    assembled = assemblers[arm].assemble(reads, output / f"cov{cov:g}x" / arm, f"{dataset}_{cov:g}_{arm}")
                    row.update(assembly_seconds=round(time.monotonic()-start,2), contigs=assembled.contigs,
                               n50=assembled.n50, error=assembled.error_message)
                    if not assembled.success or not assembled.contig_path:
                        row["outcome"] = "observed_assembly_failure"
                        raise RuntimeError(assembled.error_message or "Assembly failed")
                    fasta = Path(assembled.contig_path)
                    row["quast"] = run_quast(shutil.which("quast.py") or shutil.which("quast"), str(fasta), ref, output / f"cov{cov:g}x" / arm / "quast", threads)
                    if not row["quast"]:
                        raise RuntimeError("QUAST did not produce report.tsv")
                found = detected_genes(runner, f"ti_{dataset}_{cov:g}_{arm}", fasta, 11)
                row.update(success=True, outcome="scored", **score(found, truth), detection_seconds=found["seconds"])
            except Exception:
                row.update(error=traceback.format_exc())
                row.setdefault("outcome", "execution_or_scoring_error")
                traceback.print_exc()
            row["finished_at"] = utc()
            rows.append(row)
            write_json(output / "results.json", rows)
    # Biological assembler failure is an observed result, not a missing cell.
    write_json(out / f"titration_{dataset}_summary.json", {"cells": len(rows), "successful": sum(r["success"] for r in rows),
               "failed_cells": [r for r in rows if not r["success"]], "frozen_coverages": [float(p.stem[3:-1]) for p in inputs],
               "note": "Only existing exact subsets re-evaluated; no new subsampling or replicates."})
    if len(rows) != len(inputs) * 3 or any(r["outcome"] == "execution_or_scoring_error" for r in rows):
        raise RuntimeError("Titration had missing cells or execution/scoring errors; observed assembly failures are recorded separately")


def assembler_comparison(settings, out):
    import run_assembler_comparison as comparison
    rows = comparison.assemble_all(None, int(os.environ.get("PHASE2_THREADS", "4")))
    comparison.score_all(rows, shutil.which("quast.py") or shutil.which("quast"), int(os.environ.get("PHASE2_THREADS", "4")))
    expected = {(s, t) for s in comparison.SAMPLES for t in ("unicycler", "flye")}
    if {(r["sample"], r["tool"]) for r in rows} != expected:
        raise RuntimeError("Assembler comparison did not produce every expected cell")
    if not any(r["success"] for r in rows) or any(r["success"] and not r.get("quast") for r in rows):
        raise RuntimeError("Assembler comparison has no successful assemblies or missing QUAST scores")
    write_json(out / "assembler_comparison_summary.json", {"cells": len(rows), "successful": sum(r["success"] for r in rows),
        "observed_assembly_failures": [r for r in rows if not r["success"]],
        "note": "Failed assembly is an observation; every successful assembly must have QUAST scores."})


def abricate(settings, out):
    import run_abricate_check as check
    from nanopore_pipeline.db.reference_parsers import parse_card_header, parse_vfdb_header
    from nanopore_pipeline.utils.sequence_io import parse_fasta
    dbroot = out / "abricate_databases"
    for db, path, parser in (("vfdb", settings.VFDB_FASTA, parse_vfdb_header),
                             ("card", settings.CARD_FASTA, parse_card_header)):
        dest = dbroot / db / "sequences"
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("w") as f:
            for record in parse_fasta(path):
                ann = parser(record.header)
                if db == "vfdb":
                    match = re.search(r"\(gb\|([^)]+)\)", record.id)
                    accession = match.group(1) if match else ann.vfg_id
                    gene = ann.gene_name
                    product = ann.product
                else:
                    match = check.CARD_RE.match(record.id)
                    accession = check.norm_range(f"{match.group(1)}:{match.group(2)}") if match else record.id
                    gene, product = ann.gene_name, ann.gene_name
                # ABRicate consumes database~~~gene~~~accession~~~resistance and
                # then a space-delimited product (upstream bin/abricate line146).
                gene = re.sub(r"\s+", "_", gene).replace("~~~", "_")
                f.write(f">{db}~~~{gene}~~~{accession}~~~NA {product.replace('~~~', ' ')}\n{record.sequence}\n")
        command(["makeblastdb", "-in", dest, "-dbtype", "nucl", "-logfile", dest.parent / "makeblastdb.log"])
    def run_custom(abricate_bin, db, fasta, minid, mincov, threads):
        proc = subprocess.run(["abricate", "--datadir", str(dbroot), "--db", db, "--minid", str(minid),
                 "--mincov", str(mincov), "--threads", str(threads), "--nopath", str(fasta)],
                 check=True, text=True, capture_output=True)
        import io
        return list(csv.DictReader(io.StringIO(proc.stdout), delimiter="\t"))
    check.run_abricate = run_custom
    def custom_version(_bin):
        return {"version": subprocess.run(["abricate", "--version"], capture_output=True, text=True, check=True).stdout.strip(),
                "databases": subprocess.run(["abricate", "--datadir", str(dbroot), "--list"], capture_output=True, text=True, check=True).stdout,
                "database_source": "identical phase-two snapshots, custom datadir"}
    check.abricate_version = custom_version
    check.SOURCE_DB = settings.DATA_DIR / "reference_only.db"
    check.OUT_DIR = settings.DATA_DIR / "abricate_check_phase2"
    sys.argv = ["run_abricate_check.py", "--abricate-bin", str(Path(shutil.which("abricate")).parent),
                "--word-size", "11", "--threads", os.environ.get("PHASE2_THREADS", "4")]
    check.main()
    write_json(out / "abricate_snapshot_identity.json", {"vfdb_sha256": digest(settings.VFDB_FASTA),
               "card_sha256": digest(settings.CARD_FASTA), "database_directory": str(dbroot),
               "note": "ABRicate custom databases built from the identical phase-two FASTA, not its bundled databases."})


def plm_homology(settings, out):
    from nanopore_pipeline.utils.sequence_io import parse_fasta
    from nanopore_pipeline.plm.gene_calling import translate_cds
    plm = settings.DATA_DIR / "plm"
    translated = plm / "proteins/vfdb_setA_translated.faa"
    skipped = []
    with translated.open("w") as f:
        for r in parse_fasta(settings.VFDB_FASTA):
            protein = translate_cds(r.sequence)
            if "*" in protein or len(protein) < 30:
                skipped.append(r.id)
                continue
            f.write(f">{r.id}\n{protein}\n")
    write_json(out / "vfdb_translation.json", {"method": "NCBI table11, terminal stop removed, internal stops and <30aa rejected",
               "source_sha256": digest(settings.VFDB_FASTA), "output_sha256": digest(translated), "rejected_ids": skipped})
    db = out / "vfdb_translated"
    command(["diamond", "makedb", "--in", translated, "--db", db])
    for p in sorted((plm / "proteins").glob("*.faa")):
        if p.name == translated.name:
            continue
        command(["diamond", "blastp", "--query", p, "--db", db, "--out", plm / "leakage" / f"{p.stem}_vs_vfdb.tsv",
                 "--evalue", "1e-5", "--max-target-seqs", "1", "--threads", os.environ.get("PHASE2_THREADS", "4"),
                 "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"])
    import run_plm_experiment as experiment
    # Train/predict use unchanged cached ESM embeddings; reference-database changes do
    # not change protein sequences or their embeddings. All fits still execute remotely.
    experiment.stage_compare(plm / "kaggle_out/v2")


def plm_models(settings, out):
    import joblib
    import numpy as np
    import run_plm_experiment as experiment
    from nanopore_pipeline.plm.classifier import build_model, evaluate, plm4vf_label
    plm = settings.DATA_DIR / "plm"
    jobs = [("pLM4VF", "positive", "esm2_t33_650M_UR50D", "v2"),
            ("pLM4VF", "negative", "esm1b_t33_650M_UR50S", "v2"),
            ("esm2_3B", "positive", "esm2_t36_3B_UR50D", "v1"),
            ("esm2_3B", "negative", "esm2_t36_3B_UR50D", "v1")]
    metrics, scores, hashes = {}, {}, {}
    output = plm / "results"
    (output / "models").mkdir(parents=True, exist_ok=True)
    def load(cache, name, model):
        p = plm / "kaggle_out" / cache / "embeddings" / f"{name}.{model}.npz"
        hashes[str(p.relative_to(plm))] = digest(p)
        a = np.load(p)
        return a["ids"], a["X"]
    for setting, gram, model_name, cache in jobs:
        tr_ids, X_tr = load(cache, f"pLM4VF_{gram}_train", model_name)
        y_tr = np.array([plm4vf_label(i) for i in tr_ids])
        genome = "mrsa_reference" if gram == "positive" else "ecoli_O157H7_reference"
        g_ids, X_g = load(cache, genome, model_name)
        cols = scores.setdefault(genome, {"gene_id": list(g_ids)})
        if cols["gene_id"] != list(g_ids):
            raise RuntimeError(f"Protein ID order differs across cached embeddings for {genome}")
        key = f"{setting} {gram}"
        metrics[key] = {"model": model_name, "train_n": len(y_tr), "train_vf": int(y_tr.sum())}
        for kind in ("logreg", "stacking"):
            t0 = time.monotonic()
            model = build_model(kind, gram).fit(X_tr, y_tr)
            joblib.dump(model, output / "models" / f"{setting}_{gram}_{kind}.joblib")
            res = {"fit_seconds": round(time.monotonic()-t0, 2)}
            for part in ("test", "test_nonredundant"):
                ids, X = load(cache, f"pLM4VF_{gram}_{part}", model_name)
                res[part] = evaluate(np.array([plm4vf_label(i) for i in ids]), model.predict_proba(X)[:, 1]) | {"n": len(ids)}
            metrics[key][kind] = res
            cols[f"p_{setting}_{kind}"] = model.predict_proba(X_g)[:, 1]
            write_json(output / "test_metrics.json", metrics)
            print(key, kind, json.dumps(res), flush=True)
    for genome, cols in scores.items():
        with (output / f"{genome}_vf_scores.tsv").open("w") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(cols)
            for row in zip(*cols.values()):
                writer.writerow([row[0]] + [f"{v:.4f}" for v in row[1:]])
    experiment.stage_compare(output)
    for p in output.glob("*_compare.tsv"):
        shutil.copyfile(p, plm / "kaggle_out/v2" / p.name)
    write_json(out / "plm_cached_embeddings.json", hashes)
    write_json(out / "plm_reuse.json", {"reused": "Fixed protein train/test/genome ESM embeddings and fixed published VirulentHunter scores",
               "rerun": "all pLM4VF fits/predictions, current-VFDB DIAMOND, current nucleotide-BLAST comparison labels",
               "not_rerun": "unchanged published neural-network inference; exact source files are in input manifest"})


def plm_embeddings(settings, out):
    import gc
    import numpy as np
    import torch
    from nanopore_pipeline.plm.embedder import ESMEmbedder
    from nanopore_pipeline.utils.sequence_io import parse_sequences
    if not torch.cuda.is_available():
        raise RuntimeError("GPU unavailable: new VFDB ESM embeddings must not fall back to intensive CPU inference")
    import importlib.metadata
    write_json(out / "native_gpu_environment.json", {"python": platform.python_version(), "torch": torch.__version__,
        "cuda": torch.version.cuda, "device": torch.cuda.get_device_name(0), "fair_esm": importlib.metadata.version("fair-esm"),
        "numpy": np.__version__})
    fasta = settings.DATA_DIR / "plm/proteins/vfdb_setA_translated.faa"
    records = list(parse_sequences(fasta, validate=False))
    timings = {}
    for model in ("esm2_t33_650M_UR50D", "esm1b_t33_650M_UR50S"):
        t0 = time.monotonic()
        embedder = ESMEmbedder(model, device="cuda")
        result = embedder.embed([r.sequence for r in records])
        dest = settings.DATA_DIR / "plm/kaggle_out/round2/embeddings" / f"vfdb_setA_translated.{model}.npz"
        dest.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(dest, ids=np.array([r.id for r in records]), X=result.embeddings)
        timings[model] = {"seconds": time.monotonic()-t0, "proteins": len(records), "sha256": digest(dest)}
        del embedder, result
        gc.collect()
        torch.cuda.empty_cache()
        write_json(out / "current_vfdb_embedding_timings.json", timings)


def worker(name, project, out):
    settings = configure_worker(project, out)
    if name == "seed":
        stats = seed(settings)
        expected = json.loads((out / "runtime_reference_adaptations.json").read_text())["aro_serialization"].get("counts")
        if expected and stats["ontology"] != {"labels": expected["labels"], "parents": expected["parser_aro_parents"], "restrictions": expected["parser_aro_restrictions"]}:
            raise RuntimeError(f"Source-to-parser ontology count mismatch: {stats['ontology']} vs {expected}")
        write_json(out / "seed_counts.json", stats)
        shutil.copyfile(settings.DATA_DIR / "nanopore_pipeline.db", settings.DATA_DIR / "reference_only.db")
    elif name == "baseline":
        baseline(settings, out)
    elif name == "titration_real":
        titration(settings, out, "sakai_real")
    elif name == "titration_simulated":
        titration(settings, out, "ecoli_sim30x")
    elif name == "gene_recovery":
        import run_gene_recovery as recovery
        recovery.SOURCE_DB = settings.DATA_DIR / "reference_only.db"
        sys.argv = ["run_gene_recovery.py", "--word-size", "11"]
        recovery.main()
        rows = json.loads((recovery.OUT_DIR / "results_ws11.json").read_text())
        if {r["sample"] for r in rows if r["arm"] == "reads"} != set(recovery.CASES):
            raise RuntimeError("Gene recovery did not score all raw-read arms")
    elif name == "assembler_comparison":
        assembler_comparison(settings, out)
    elif name == "abricate":
        abricate(settings, out)
    elif name == "plm_homology":
        plm_homology(settings, out)
    elif name == "plm_embeddings":
        plm_embeddings(settings, out)
    elif name == "plm_models":
        plm_models(settings, out)
    elif name == "plm_round2":
        import run_plm_round2
        run_plm_round2.main()
    else:
        raise ValueError(name)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--worker")
    ap.add_argument("--project", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--input-root", type=Path, default=Path("/kaggle/input"))
    ap.add_argument("--work-root", type=Path, default=Path("/kaggle/working/phase2"))
    args = ap.parse_args()
    if args.worker:
        if not str(args.project.resolve()).startswith("/kaggle/working/"):
            raise RuntimeError("Worker is restricted to the isolated Kaggle project")
        worker(args.worker, args.project.resolve(), args.out.resolve())
        return
    if not Path("/kaggle/working").is_dir():
        raise RuntimeError("Run this script in Kaggle; local scientific workloads are forbidden")
    work = args.work_root
    if not work.resolve().is_relative_to(Path("/kaggle/working")):
        raise RuntimeError("Work root must remain under /kaggle/working")
    out, project, envprefix = work / "evidence", work / "project", work / "toolenv"
    out.mkdir(parents=True, exist_ok=True)
    journal = {"phase": 2, "started_at": utc(), "host": platform.platform(), "stages": [],
               "scientific_limits": ["Homology determinants and heuristic risk are not proof of clinical pathogenicity.",
                 "T3 is simulated; T6 is a synthetic two-run mixture.", "T8 background genomes can carry genuine virulence homologs and AMR determinants.",
                 "Titration cells are nested subsets, not independent biological replicates.",
                 "GFF category recall and reference-relative gene recovery are proxy measurements."]}
    def stage(name, cmd, timeout=7200):
        row = {"name": name, "started_at": utc(), "command": list(map(str, cmd)), "status": "running"}
        journal["stages"].append(row)
        write_json(out / "run_status.json", journal)
        t0 = time.monotonic()
        try:
            with (out / f"{name}.log").open("w") as log:
                proc = subprocess.Popen(list(map(str, cmd)), cwd=project if project.exists() else work,
                     env={**os.environ, "MAMBA_ROOT_PREFIX": str(work / "mamba"), "PHASE2_THREADS": "4",
                          "PYTHONPATH": str(project), "PYTHONUNBUFFERED": "1", "OMP_NUM_THREADS": "4",
                          "NANOPORE_DB_URL": f"sqlite:///{project / 'data/nanopore_pipeline.db'}",
                          "OPENBLAS_NUM_THREADS": "4", "MKL_NUM_THREADS": "4"},
                     stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
                try:
                    proc.wait(timeout=timeout)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                    raise
            row.update(status="completed" if proc.returncode == 0 else "failed", returncode=proc.returncode)
        except Exception:
            row.update(status="failed", error=traceback.format_exc())
        row.update(finished_at=utc(), seconds=round(time.monotonic()-t0,2))
        write_json(out / "run_status.json", journal)
        print(json.dumps(row), flush=True)
        return row["status"] == "completed"
    try:
        archives = list(args.input_root.rglob("project_bundle.tar.gz.bin")) + list(args.input_root.rglob("project.tar.gz"))
        if len(archives) != 1:
            raise RuntimeError(f"Expected exactly one project.tar.gz, found {archives}")
        source = archives[0].parent
        input_manifest_path = source / "input_manifest.json"
        input_manifest = json.loads(input_manifest_path.read_text())
        shutil.copyfile(input_manifest_path, out / "input_manifest.json")
        if digest(archives[0]) != input_manifest["archive"]["sha256"]:
            raise RuntimeError("Project archive SHA-256 does not match the frozen input manifest")
        snapshot = source / "reference_snapshot"
        packed_snapshots = list(source.rglob("reference_snapshot.tar.gz.bin"))
        if packed_snapshots:
            if len(packed_snapshots) != 1:
                raise RuntimeError("Ambiguous packed reference snapshots")
            snapshot = work / "frozen_reference_snapshot"
            snapshot.mkdir()
            safe_extract(packed_snapshots[0], snapshot)
            if not (snapshot / "manifest.json").exists():
                candidates = list(snapshot.rglob("manifest.json"))
                if len(candidates) != 1:
                    raise RuntimeError("Packed reference snapshot manifest is ambiguous")
                snapshot = candidates[0].parent
        if not snapshot.is_dir():
            manifests = [p for p in source.rglob("manifest.json") if "reference_snapshot" in str(p)]
            if len(manifests) != 1:
                raise RuntimeError("Cannot locate unambiguous reference snapshot manifest")
            snapshot = manifests[0].parent
        shutil.copytree(snapshot, out / "reference_snapshot", dirs_exist_ok=True)
        reference_manifest = json.loads((snapshot / "manifest.json").read_text())
        if reference_manifest.get("status") != "complete":
            raise RuntimeError("Reference snapshot manifest is not complete")
        for row in reference_manifest["files"]:
            p = snapshot / row["path"]
            if not p.resolve().is_relative_to(snapshot.resolve()) or digest(p) != row["sha256"]:
                raise RuntimeError(f"Reference checksum validation failed: {row['path']}")
        journal["project_archive_sha256"] = digest(archives[0])
        journal["reference_manifest_sha256"] = digest(snapshot / "manifest.json")
        if journal["reference_manifest_sha256"] != input_manifest["reference_manifest_sha256"]:
            raise RuntimeError("Reference manifest does not match input manifest")
        if project.exists():
            raise RuntimeError("Fresh run requires an empty project directory; refusing ambiguous cached results")
        project.mkdir()
        safe_extract(archives[0], project)
        for row in input_manifest["files"]:
            p = project / row["path"]
            if not p.resolve().is_relative_to(project.resolve()) or digest(p) != row["sha256"]:
                raise RuntimeError(f"Project input checksum validation failed: {row['path']}")
        if not (project / "config/settings.py").exists():
            raise RuntimeError("project.tar.gz must have config/, nanopore_pipeline/ and root scripts at its root")
        # Keep historical inputs, but move generated results away from all live paths.
        historical = work / "historical_inputs"
        historical.mkdir()
        for rel in ("data/vfdb", "data/card", "data/results", "data/assemblies", "data/assemblies_compare", "data/gene_recovery", "data/abricate_check"):
            p = project / rel
            if p.exists():
                shutil.move(str(p), historical / p.name)
        for p in (project / "data").glob("*.db*"):
            shutil.move(str(p), historical / p.name)
        # Old ML outputs are inputs only; hide summaries until recomputed. Fixed
        # protein embeddings and neural-network score files remain available.
        for p in (project / "data/plm").rglob("*_summary.json"):
            dest = historical / "plm" / p.relative_to(project / "data/plm")
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(p), dest)
        shutil.copytree(snapshot / "vfdb", project / "data/vfdb")
        shutil.copytree(snapshot / "card", project / "data/card")
        aro_runtime = prepare_runtime_references(project, out)
        (project / "data/results").mkdir(parents=True)
        with (project / "config/settings.py").open("a") as f:
            f.write("\n# Phase-two isolated runtime overrides; historical source is unchanged.\nBLAST_NUM_THREADS = 4\nDIAMOND_NUM_THREADS = 4\n")
            f.write("CARD_ARO_OWL = Path(" + repr(str(aro_runtime)) + ")\n")
            f.write("REFERENCE_PROVENANCE = __import__('json').loads(" + repr((snapshot / "manifest.json").read_text()) + ")\n")
        # Install a separate CPU/tool environment. Record exact solved builds instead
        # of claiming that moving unpinned package names are reproducible versions.
        micromamba = work / "micromamba"
        archive = work / "micromamba.tar.bz2"
        urllib.request.urlretrieve("https://micro.mamba.pm/api/micromamba/linux-64/latest", archive)
        with tarfile.open(archive) as tar:
            micromamba.write_bytes(tar.extractfile("bin/micromamba").read())
        micromamba.chmod(0o755)
        journal["micromamba_sha256"] = digest(micromamba)
        if not stage("install_tools", [micromamba, "create", "-y", "-p", envprefix, "--override-channels", "--strict-channel-priority", "-c", "conda-forge", "-c", "bioconda",
               "python=3.11", "pip", "blast", "diamond", "flye", "unicycler", "quast", "abricate", "pyrodigal", "scikit-learn", "joblib", "xgboost", "lightgbm", "catboost"], 2400):
            raise RuntimeError("Remote tool installation failed; inspect install_tools.log")
        python = envprefix / "bin/python"
        envcmd = [micromamba, "run", "-p", envprefix]
        if not stage("install_python", envcmd + [python, "-m", "pip", "install", "-r", project / "requirements.txt"], 1200):
            raise RuntimeError("Python dependency installation failed")
        stage("environment_explicit", [micromamba, "list", "-p", envprefix, "--explicit"], 120)
        stage("pip_freeze", envcmd + [python, "-m", "pip", "freeze"], 120)
        stage("tool_versions", envcmd + [python, "-c", "import subprocess; cmds=[['blastn','-version'],['diamond','version'],['flye','--version'],['unicycler','--version'],['quast.py','--version'],['abricate','--version']]; [(print(c,flush=True),subprocess.run(c,check=True)) for c in cmds]"], 120)
        runner = work / "run_phase2.py"
        shutil.copyfile(__file__, runner)
        def w(name):
            return envcmd + [python, runner, "--worker", name, "--project", project, "--out", out]
        if not stage("seed", w("seed"), 600):
            raise RuntimeError("Current reference parsing/seeding failed")
        stage("unit_tests", envcmd + [python, "-m", "pytest", "nanopore_pipeline/tests", "-q", "--junitxml="+str(out / "pytest.xml")], 1200)
        stage("baseline", w("baseline"), 18000)
        stage("assembler_comparison", w("assembler_comparison"), 7200)
        stage("gene_recovery", w("gene_recovery"), 7200)
        stage("titration_real", w("titration_real"), 10800)
        stage("titration_simulated", w("titration_simulated"), 7200)
        stage("abricate", w("abricate"), 1800)
        plm_ok = stage("plm_homology", w("plm_homology"), 3600)
        stage("plm_models", w("plm_models"), 10800)
        # Cached embeddings of the unchanged proteins are valid. Only the refreshed
        # VFDB reference embeddings need new GPU inference for the similarity search.
        gpu_ok = False
        if plm_ok:
            native_install = stage("install_gpu_python", [sys.executable, "-m", "pip", "install", "fair-esm==2.0.0", "-r", project / "requirements.txt"], 1200)
            if native_install:
                gpu_ok = stage("plm_embeddings", [sys.executable, runner, "--worker", "plm_embeddings", "--project", project, "--out", out], 10800)
            if gpu_ok:
                stage("plm_round2", w("plm_round2"), 7200)
        journal["finished_at"] = utc()
        journal["status"] = "completed" if all(s["status"] == "completed" for s in journal["stages"]) and plm_ok and gpu_ok else "partial"
    except Exception:
        journal.update(status="failed", finished_at=utc(), fatal_error=traceback.format_exc())
        traceback.print_exc()
    finally:
        write_json(out / "run_status.json", journal)
        # The environment and historical caches are excluded; scientific outputs and
        # logs stay inspectable in the kernel output, with checksums for transport.
        files = []
        for root in (out, project / "data"):
            if root.exists():
                for p in sorted(root.rglob("*")):
                    if p.is_file() and p.name != "output_checksums.json":
                        files.append({"path": str(p.relative_to(work)), "bytes": p.stat().st_size, "sha256": digest(p)})
        write_json(out / "output_checksums.json", files)
        # A compact download contains newly computed evidence without the installed
        # toolchain or immutable raw reads. Full isolated data stay in kernel output.
        with tarfile.open(work / "phase2_results.tar.gz", "w:gz", compresslevel=3) as tar:
            tar.add(out, arcname="evidence")
            for rel in ("data/results", "data/assemblies_compare", "data/gene_recovery", "data/abricate_check_phase2", "data/titration_phase2", "data/plm/results"):
                p = project / rel
                if p.exists():
                    tar.add(p, arcname=rel)
            for rel in ("data/plm/kaggle_out/round2/round2_summary.json", "data/plm/kaggle_out/v2/compare_summary.json"):
                p = project / rel
                if p.exists():
                    tar.add(p, arcname=rel)
        write_json(work / "phase2_results_transport.json", {"path": "phase2_results.tar.gz",
                   "bytes": (work / "phase2_results.tar.gz").stat().st_size,
                   "sha256": digest(work / "phase2_results.tar.gz")})
        # These are only this run's downloaded environment files, not project data.
        # Save package/build manifests above, then avoid uploading multi-GB tooling.
        for p in (envprefix, work / "mamba"):
            if p.exists():
                shutil.rmtree(p)
        for p in (work / "micromamba.tar.bz2", work / "micromamba"):
            p.unlink(missing_ok=True)
        print("PHASE2_FINAL", json.dumps(journal), flush=True)
    if journal.get("status") != "completed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
