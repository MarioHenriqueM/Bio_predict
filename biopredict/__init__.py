"""BioPredict AI — pipeline genômico de predição de resistência antimicrobiana.

Fluxo de 3 estágios a partir de um FASTA de nucleotídeos:
    1. identificação de espécie por assinatura de k-mers;
    2. morfologia e Gram por lookup determinístico da espécie;
    3. detecção de genes AMR adquiridos + predição de resistência por antibiótico.

Ferramenta de apoio in silico para biólogos — não substitui o antibiograma
de bancada nem é validada clinicamente.
"""

__version__ = "0.2.0"
