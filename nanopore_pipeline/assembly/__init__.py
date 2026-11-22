"""
Assembly module for Nanopore reads.
Provides de novo assembly to reduce overlapping read redundancy before alignment.

Assemblers available:
- FlyeAssembler   — optimized for metagenomics, noisy long reads (Nanopore/PacBio)
- UnicyclerAssembler — optimized for single bacterial isolates, hybrid assembly
"""

from .flye_wrapper import FlyeAssembler, AssemblyResult
from .unicycler_wrapper import UnicyclerAssembler, UnicyclerResult

__all__ = ["FlyeAssembler", "AssemblyResult", "UnicyclerAssembler", "UnicyclerResult"]
