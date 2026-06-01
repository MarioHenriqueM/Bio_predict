"""Estágio 1 — download de genomas de referência do NCBI.

Baixa assemblies RefSeq das espécies do projeto para `data/genomes/`, formando
o conjunto de treino do classificador de espécie. `Bio.Entrez` descobre os
assemblies; o FASTA genômico é baixado por HTTPS, em paralelo (o FTP do NCBI
limita a banda por conexão — várias conexões simultâneas encurtam muito o
tempo total). Idempotente: pula o que já foi baixado.

Uso:
    python -m biopredict.stage1_species.download                  # ~15/espécie
    python -m biopredict.stage1_species.download --per-species 2  # teste rápido
"""

from __future__ import annotations

import argparse
import gzip
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from Bio import Entrez

from biopredict.core.config import Config
from biopredict.core.logger import get_logger

_log = get_logger("stage1.download")

# Espécies do conjunto fechado (devem casar com data/reference/species_traits.yaml).
SPECIES = [
    "Escherichia coli",
    "Klebsiella pneumoniae",
    "Staphylococcus aureus",
    "Pseudomonas aeruginosa",
    "Acinetobacter baumannii",
    "Salmonella enterica",
]

# Espécies fora do conjunto — usadas apenas para calibrar o limiar de rejeição.
OUTGROUP = [
    "Bacillus subtilis",
    "Enterococcus faecalis",
    "Listeria monocytogenes",
]


def _discover_assemblies(species: str, n: int) -> list[tuple[str, str]]:
    """Descobre até `n` assemblies RefSeq de uma espécie -> [(accession, ftp_path)]."""
    term = (
        f'"{species}"[Organism] AND latest_refseq[filter] AND "complete genome"[filter]'
    )
    handle = Entrez.esearch(db="assembly", term=term, retmax=n)
    search = Entrez.read(handle)
    handle.close()

    uids = search["IdList"]
    if not uids:
        return []

    handle = Entrez.esummary(db="assembly", id=",".join(uids))
    summaries = Entrez.read(handle)
    handle.close()

    docs = summaries["DocumentSummarySet"]["DocumentSummary"]
    out: list[tuple[str, str]] = []
    for doc in docs:
        ftp = doc.get("FtpPath_RefSeq", "")
        acc = doc.get("AssemblyAccession", "")
        if ftp and acc:
            out.append((acc, ftp))
    return out


def _download_one(job: tuple[str, str, Path]) -> bool:
    """Baixa e descomprime o FASTA genômico de um assembly. Idempotente.

    `job` = (accession, ftp_path, dest). Pensado para rodar numa thread.
    Tenta até 3 vezes — a conexão com o FTP do NCBI cai com frequência
    (IncompleteRead).
    """
    accession, ftp_path, dest = job
    if dest.exists():
        _log.info("ja existe, pulando: %s", dest.name)
        return True
    basename = ftp_path.rstrip("/").split("/")[-1]
    url = f"{ftp_path.replace('ftp://', 'https://')}/{basename}_genomic.fna.gz"
    for attempt in range(1, 4):
        try:
            resp = requests.get(url, timeout=300)
            resp.raise_for_status()
            data = gzip.decompress(resp.content)
            if not data.startswith(b">"):
                raise ValueError("conteudo descomprimido nao parece FASTA")
            dest.write_bytes(data)
            _log.info("baixado: %s (%d bytes)", dest.name, len(data))
            return True
        except (requests.RequestException, OSError, ValueError) as exc:
            _log.warning("tentativa %d/3 de %s falhou: %s", attempt, accession, exc)
            time.sleep(2 * attempt)
    _log.error("desistindo de %s apos 3 tentativas", accession)
    return False


def _collect_jobs(species_list: list[str], n: int, root: Path) -> list[tuple]:
    """Descobre os assemblies e monta a lista de jobs (accession, ftp, dest)."""
    jobs: list[tuple[str, str, Path]] = []
    for species in species_list:
        dest_dir = root / species.replace(" ", "_")
        dest_dir.mkdir(parents=True, exist_ok=True)
        try:
            assemblies = _discover_assemblies(species, n)
        except Exception as exc:  # rede/formato — não derrubar as demais espécies
            _log.error("falha ao descobrir assemblies de %s: %s", species, exc)
            continue
        _log.info("%s: %d assemblies encontrados", species, len(assemblies))
        for accession, ftp_path in assemblies:
            jobs.append((accession, ftp_path, dest_dir / f"{accession}.fna"))
    return jobs


def download_all(
    n_per_species: int = 15, n_outgroup: int = 3, workers: int = 8
) -> None:
    """Baixa o conjunto completo: as 6 espécies + o outgroup, em paralelo."""
    config = Config()
    if config.ncbi_email:
        Entrez.email = config.ncbi_email
        _log.info("contato NCBI: %s", config.ncbi_email)
    else:
        _log.warning("NCBI_EMAIL ausente — requisicoes anonimas, sujeitas a limite")

    jobs = _collect_jobs(SPECIES, n_per_species, config.genomes_dir)
    jobs += _collect_jobs(OUTGROUP, n_outgroup, config.genomes_dir / "_outgroup")
    _log.info("baixando %d genomas com %d conexoes paralelas...", len(jobs), workers)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(_download_one, jobs))
    _log.info("concluido: %d de %d genomas obtidos", sum(results), len(jobs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Baixa genomas de referência do NCBI para o estágio 1."
    )
    parser.add_argument("--per-species", type=int, default=15)
    parser.add_argument("--outgroup", type=int, default=3)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    download_all(args.per_species, args.outgroup, args.workers)
