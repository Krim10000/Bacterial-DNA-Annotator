"""Candidatos de loops de ADN mediados por proteínas, por especie.

Usa solo archivos locales: genoma, genes, operones, promotores y proteoma
(`tf_candidates`). No descarga datos ni lee operadores/PWMs curadas.
"""
from .io import GenomeData, load_genome_data, resolve_genome
from .pipeline import AbInitioParams, run_species, write_outputs
from .treemm import run_treemm
from .halfsites import halfsite_pairs

__all__ = ["GenomeData", "load_genome_data", "resolve_genome",
           "AbInitioParams", "run_species", "write_outputs",
           "run_treemm", "halfsite_pairs"]
