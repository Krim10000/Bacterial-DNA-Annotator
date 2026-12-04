"""Descubrimiento de loops de ADN a partir de motivos y geometría.

No usa la anotación del loop como entrada: recibe un modelo de unión del TF
(PWM) y una región genómica, escanea sitios, los empareja y emite hipótesis.
"""
from .motif import Hit, pwm_from_sequences, read_fasta, read_prodoric_sites, scan
from .discover import discover, write_outputs

__all__ = ["Hit", "pwm_from_sequences", "read_fasta", "read_prodoric_sites",
           "scan", "discover", "write_outputs"]
