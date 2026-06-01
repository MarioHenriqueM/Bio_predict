"""Estágio 3c — download das sequências de referência de gyrA e parC.

Baixa via `Bio.Entrez` os genes cromossômicos `gyrA` e `parC` de cada
uma das 6 espécies do projeto, num único FASTA com header
`>gene|Especie_com_underscores|accession`. Idempotente: se o arquivo de
saída já existe, pula.

Uso:
    python -m biopredict.stage3_resistance.download_chromosomal

Pré-requisito: `NCBI_EMAIL` em `.env` (mesma chave usada pelo Estágio 1).
Requer rede estável para o NCBI — vide `docs/Provedora_problens.md` se o
download travar.
"""

from __future__ import annotations

import time

from Bio import Entrez, SeqIO

from biopredict.core.config import Config
from biopredict.core.logger import get_logger

_log = get_logger("stage3.download_chromosomal")


# Espécies do conjunto fechado, com nome formatado para header
# `gene|Especie_com_underscores`.
_SPECIES = [
    "Escherichia coli",
    "Klebsiella pneumoniae",
    "Staphylococcus aureus",
    "Pseudomonas aeruginosa",
    "Acinetobacter baumannii",
    "Salmonella enterica",
]
_GENES = ["gyrA", "parC"]


def _query(gene: str, species: str) -> str:
    """Monta a query do NCBI para localizar o CDS do gene na espécie.

    Restringe a RefSeq e prioriza o gene canônico para reduzir ambiguidade
    (paralogos como `parE` ou genes hipotéticos com nomes similares).
    """
    return (
        f'"{species}"[Organism] AND {gene}[Gene Name] '
        f"AND refseq[Filter] AND biomol_genomic[Properties]"
    )


def _fetch_one(gene: str, species: str) -> tuple[str, str] | None:
    """Busca o melhor candidato para o par (gene, espécie). Devolve
    (header, sequência) ou None se a busca falhar."""
    term = _query(gene, species)
    try:
        handle = Entrez.esearch(db="nuccore", term=term, retmax=1, sort="relevance")
        search = Entrez.read(handle)
        handle.close()
    except Exception as exc:
        _log.warning("esearch falhou para %s %s: %s", gene, species, exc)
        return None
    uids = search.get("IdList", [])
    if not uids:
        _log.warning("nenhum hit para %s %s", gene, species)
        return None

    try:
        handle = Entrez.efetch(
            db="nuccore", id=uids[0], rettype="fasta", retmode="text"
        )
        record = next(SeqIO.parse(handle, "fasta"))
        handle.close()
    except Exception as exc:
        _log.warning("efetch falhou para %s %s: %s", gene, species, exc)
        return None

    accession = record.id
    species_key = species.replace(" ", "_")
    header = f"{gene}|{species_key}|{accession}"
    return header, str(record.seq).upper()


def download_chromosomal(config: Config | None = None) -> None:
    """Baixa as referências dos genes cromossômicos e grava no FASTA."""
    config = config or Config()
    if config.ncbi_email:
        Entrez.email = config.ncbi_email
    else:
        _log.warning("NCBI_EMAIL ausente — requisições anônimas, sujeitas a limite")

    out_path = config.chromosomal_genes_path
    if out_path.exists():
        _log.info("arquivo já existe, pulando: %s", out_path)
        return

    out_path.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with open(out_path, "w", encoding="utf-8") as out:
        for species in _SPECIES:
            for gene in _GENES:
                item = _fetch_one(gene, species)
                if item is None:
                    continue
                header, seq = item
                if not seq or set(seq) - set("ACGTN"):
                    _log.warning("sequência inválida para %s — pulando", header)
                    continue
                out.write(f">{header}\n{seq}\n")
                written += 1
                _log.info("baixado: %s (%d bp)", header, len(seq))
                time.sleep(0.4)  # respeitar limite do NCBI

    _log.info("concluído: %d sequência(s) escritas em %s", written, out_path)


if __name__ == "__main__":
    download_chromosomal()
