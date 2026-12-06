"""
Choose an assembler (or none) from read coverage, before assembling.

Evidence behind the rule (run_titration.py, run_gene_recovery.py): at very low coverage
assembly loses genes that the raw reads still carry (contigs cover too little of the
genome), so reads are aligned directly. Above the cut-off an assembler is used.

Coverage needs the genome size, so the caller must supply it; for an unknown genome or a
mixed sample coverage cannot be estimated and the safe choice is no assembly.

The thresholds in ``config.settings`` come from the real-read coverage titration on one
strain (Sakai, one run per cell) and sit between the tested levels, so re-check them on other
strains and read chemistries before treating them as general. ``settings.AUTO_THRESHOLD_BASIS``
says so wherever a decision is shown.

Read accuracy is deliberately NOT used. The Phred mean is not a reliable accuracy estimate
(it is descriptive only elsewhere in this project) and the comparison runs did not show an
accuracy effect: two samples with the same read identity differed only in coverage.

``decision_record`` turns a choice (automatic or the user's own) into the plain dict that the
API job status, the website and the report export all show, so every surface states the same
assembler, coverage, reason and thresholds.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

from config import settings

@dataclass(frozen=True)
class AssemblerChoice:
    assembler: str          # "none", "flye" or "unicycler"
    coverage: float | None  # estimated coverage, None when it cannot be computed
    reason: str
    # Bases in reads >= min_read_length, i.e. what the assemblers would receive.
    assembler_input_bases: int | None = None


def assembler_input_bases(read_lengths: Sequence[int],
                          min_read_length: int = settings.ASSEMBLY_MIN_READ_LENGTH) -> int:
    return sum(n for n in read_lengths if n >= min_read_length)


def estimate_coverage(read_lengths: Sequence[int], genome_size_bp: int | None,
                      min_read_length: int = settings.ASSEMBLY_MIN_READ_LENGTH) -> float | None:
    """Coverage of the reads that assemblers actually receive (>= ``min_read_length``)."""
    if not genome_size_bp or genome_size_bp <= 0:
        return None
    return assembler_input_bases(read_lengths, min_read_length) / genome_size_bp


def choose_assembler(read_lengths: Sequence[int], genome_size_bp: int | None,
                     min_read_length: int = settings.ASSEMBLY_MIN_READ_LENGTH,
                     input_kind: str | None = None) -> AssemblerChoice:
    """Apply the coverage rule.

    ``input_kind`` (``utils.input_kind.classify_input``) only changes the explanation: an
    input that already looks assembled has ~1x "coverage" and gets no assembly anyway, but
    "assembly would lose genes" would be the wrong reason to give.
    """
    bases = assembler_input_bases(read_lengths, min_read_length)
    coverage = estimate_coverage(read_lengths, genome_size_bp, min_read_length)
    if input_kind == "assembly":
        return AssemblerChoice(
            "none", coverage,
            "the input already looks like assembled sequence (few, very long sequences), "
            "so it is searched directly instead of being assembled again", bases)
    if coverage is None:
        return AssemblerChoice(
            "none", None,
            "genome size unknown (sample declared mixed or of unknown composition), so the "
            "coverage of a single genome cannot be estimated and the automatic rule does not "
            "assemble; the raw reads are searched. This is a conservative default, not evidence "
            "that assembly would fail", bases)
    if coverage < settings.AUTO_MIN_ASSEMBLY_COVERAGE:
        return AssemblerChoice(
            "none", coverage,
            f"estimated coverage {coverage:.1f}x is below the provisional "
            f"{settings.AUTO_MIN_ASSEMBLY_COVERAGE:g}x cut-off, where assembly lost genes in the "
            "titration; aligning raw reads", bases)
    if coverage >= settings.AUTO_UNICYCLER_MIN_COVERAGE:
        return AssemblerChoice(
            "unicycler", coverage,
            f"estimated coverage {coverage:.1f}x is at or above the provisional "
            f"{settings.AUTO_UNICYCLER_MIN_COVERAGE:g}x cut-off", bases)
    return AssemblerChoice(
        "flye", coverage,
        f"estimated coverage {coverage:.1f}x is between the provisional "
        f"{settings.AUTO_MIN_ASSEMBLY_COVERAGE:g}x and {settings.AUTO_UNICYCLER_MIN_COVERAGE:g}x "
        "cut-offs", bases)


def flye_genome_size_arg(genome_size_bp: int) -> str:
    """Flye ``--genome-size`` for the automatic isolate path."""
    return f"{genome_size_bp / 1e6:.1f}m"


def decision_record(requested: str, choice: Optional[AssemblerChoice] = None, *,
                    sample_composition: Optional[str] = None,
                    genome_size_bp: Optional[int] = None,
                    flye_settings: Optional[dict] = None,
                    min_read_length: Optional[int] = None) -> dict:
    """Plain-dict description of which assembler runs and why.

    ``requested`` is what the user asked for ("none", "flye", "unicycler" or "auto");
    ``choice`` is required for "auto" and ignored otherwise. ``flye_settings`` (from
    ``FlyeAssembler.settings_record``) and ``min_read_length`` describe a manual run
    whose settings the user changed; without them the server defaults are recorded.
    """
    automatic = requested == "auto"
    if automatic and choice is None:
        raise ValueError("an automatic decision record needs the AssemblerChoice")
    selected = choice.assembler if automatic else requested

    flye_mode = flye_genome_size = flye_read_type = flye_min_overlap = flye_iterations = None
    if selected == "flye":
        flye_read_type, flye_min_overlap = settings.FLYE_READ_TYPE, settings.FLYE_MIN_OVERLAP
        flye_iterations = settings.FLYE_ITERATIONS
        if automatic:
            # Automatic selection needs a known genome size, i.e. a single isolate, so
            # Flye runs in isolate mode (--meta is for mixtures).
            flye_mode, flye_genome_size = "isolate", flye_genome_size_arg(genome_size_bp)
        elif flye_settings is not None:
            flye_mode, flye_genome_size = flye_settings["mode"], flye_settings["genome_size"]
            flye_read_type = flye_settings["read_type"]
            flye_min_overlap = flye_settings["min_overlap"]
            flye_iterations = flye_settings["iterations"]
        else:
            flye_mode = "metagenome" if settings.FLYE_META_MODE else "isolate"
            flye_genome_size = settings.FLYE_GENOME_SIZE
    read_filter = (min_read_length if min_read_length is not None and not automatic
                   else settings.ASSEMBLY_MIN_READ_LENGTH)

    if automatic:
        reason = choice.reason
    elif requested == "none":
        reason = "chosen by the user: the input is searched directly, without assembly"
    else:
        reason = f"chosen by the user: {requested.capitalize()} assembles the reads before the search"

    return {
        "requested": requested,
        "selected": selected,
        "decided_by": "automatic" if automatic else "user",
        "sample_composition": sample_composition if automatic else None,
        "genome_size_bp": genome_size_bp if automatic else None,
        "estimated_coverage": (round(choice.coverage, 2)
                               if automatic and choice.coverage is not None else None),
        "assembler_input_bases": choice.assembler_input_bases if automatic else None,
        "min_read_length": read_filter,
        "reason": reason,
        "thresholds": ({"min_assembly_coverage": settings.AUTO_MIN_ASSEMBLY_COVERAGE,
                        "unicycler_min_coverage": settings.AUTO_UNICYCLER_MIN_COVERAGE}
                       if automatic else None),
        "provisional": automatic,
        "threshold_basis": settings.AUTO_THRESHOLD_BASIS if automatic else None,
        "flye_mode": flye_mode,
        "flye_genome_size": flye_genome_size,
        "flye_read_type": flye_read_type,
        # None with Flye selected means Flye chose it itself (never below 1000 bp).
        "flye_min_overlap": flye_min_overlap,
        "flye_iterations": flye_iterations,
        "notes": _setting_notes(selected, read_filter, flye_min_overlap, automatic),
        # Filled in after the run: assembly status and contig statistics.
        "outcome": None,
    }


def _setting_notes(selected: str, min_read_length: int,
                   flye_min_overlap: Optional[int], automatic: bool) -> list[str]:
    """Plain-language cautions about the chosen settings, shown with the decision."""
    notes = []
    if selected == "flye":
        floor = flye_min_overlap or settings.FLYE_MIN_OVERLAP_RANGE[0]
        if min_read_length < floor:
            notes.append(
                f"Reads shorter than {floor:,} bp cannot overlap other reads in Flye, whose "
                f"minimum overlap is {floor:,} bp (Flye accepts no value below "
                f"{settings.FLYE_MIN_OVERLAP_RANGE[0]:,}). Keeping them adds little to the assembly.")
    if selected == "unicycler" and not automatic:
        notes.append(
            "Unicycler is designed for a single bacterial isolate and has no setting for "
            "mixed samples. For a mixture, Flye in metagenome mode is the better choice.")
    return notes


def summarise_decision(decision: Optional[dict]) -> str:
    """One plain-text line for reports, e.g. the HTML risk dashboard."""
    if not decision:
        return "Assembly decision not recorded for this run."
    selected = decision.get("selected", "none")
    tool = "no assembly" if selected == "none" else selected.capitalize()
    if selected == "flye" and decision.get("flye_mode"):
        details = [f"{decision['flye_mode']} mode"]
        if decision.get("flye_read_type"):
            details.append(f"--{decision['flye_read_type']}")
        details.append(f"--genome-size {decision.get('flye_genome_size')}")
        if "flye_min_overlap" in decision:
            overlap = decision.get("flye_min_overlap")
            details.append(f"--min-overlap {overlap}" if overlap else "minimum overlap chosen by Flye")
        if decision.get("flye_iterations") is not None:
            details.append(f"{decision['flye_iterations']} polishing iteration(s)")
        tool += f" ({', '.join(details)})"
    who = "automatic selection" if decision.get("decided_by") == "automatic" else "user choice"
    text = f"Assembly: {tool}, by {who}. Reason: {decision.get('reason', 'not recorded')}."
    outcome = decision.get("outcome") or {}
    if outcome.get("searched"):
        text += f" Searched: {outcome['searched']}."
    if decision.get("provisional"):
        text += " " + (decision.get("threshold_basis") or "Provisional thresholds.")
    return text
