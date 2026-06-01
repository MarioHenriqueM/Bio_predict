"""Estágio 3 — download das sequências de referência de genes AMR.

Baixa o banco de CDS do NCBI AMRFinderPlus, filtra as famílias de genes
listadas em `amr_genes.yaml` e salva um FASTA curado em
`data/reference/amr_sequences.fasta`. Cada sequência recebe um header
`>familia|accession|alelo` — o detector agrupa por família.

Uso:
    python -m biopredict.stage3_resistance.download
"""

from __future__ import annotations

import io
import time

import requests
import yaml
from Bio import SeqIO

from biopredict.core.config import Config
from biopredict.core.logger import get_logger

_log = get_logger("stage3.download")

_AMRFINDER_CDS = (
    "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/"
    "AMRFinderPlus/database/latest/AMR_CDS.fa"
)
_MAX_PER_FAMILY = 25  # variantes/alelos por família — cobertura sem inflar


def _normalize(name: str) -> str:
    """Reduz um nome de gene a letras/dígitos minúsculos, para comparação robusta.

    Assim `aac(6')-Ib` e a família `aac6` ficam comparáveis: ambos viram
    'aac6...'; idem `tet(A)` vs `tetA`.
    """
    return "".join(c for c in name.lower() if c.isalnum())


def _load_families(config: Config) -> list[str]:
    """Lê as famílias de genes-alvo de `amr_genes.yaml`."""
    with open(config.amr_genes_path, encoding="utf-8") as f:
        data = yaml.safe_load(f) or {}
    return list(data.get("genes", {}).keys())


def _match_family(gene_symbol: str, families: list[str]) -> str | None:
    """Devolve a família cujo nome normalizado prefixa o gene, ou None."""
    norm = _normalize(gene_symbol)
    for family in families:
        if norm.startswith(_normalize(family)):
            return family
    return None


def _fetch(url: str) -> bytes:
    """Baixa uma URL com até 3 tentativas (a conexão do NCBI é instável)."""
    for attempt in range(1, 4):
        try:
            resp = requests.get(url, timeout=300)
            resp.raise_for_status()
            return resp.content
        except requests.RequestException as exc:
            _log.warning("tentativa %d/3 falhou: %s", attempt, exc)
            time.sleep(3 * attempt)
    raise RuntimeError(f"nao foi possivel baixar {url}")


def download_amr_sequences(config: Config | None = None) -> None:
    """Baixa o banco do AMRFinderPlus e cura o FASTA de referência dos genes AMR."""
    config = config or Config()
    families = _load_families(config)
    _log.info("familias-alvo (%d): %s", len(families), ", ".join(families))

    _log.info("baixando o banco de CDS do AMRFinderPlus...")
    raw = _fetch(_AMRFINDER_CDS)
    _log.info("banco baixado: %d bytes", len(raw))
    text = raw.decode("utf-8", "replace")

    selected: list[tuple[str, str]] = []
    per_family: dict[str, int] = {fam: 0 for fam in families}
    for record in SeqIO.parse(io.StringIO(text), "fasta"):
        parts = record.id.split("|")
        if len(parts) < 6:
            continue
        gene_symbol = parts[5]
        family = _match_family(gene_symbol, families)
        if family is None or per_family[family] >= _MAX_PER_FAMILY:
            continue
        seq = str(record.seq).upper()
        if not seq or set(seq) - set("ACGTN"):
            continue
        selected.append((f"{family}|{parts[0]}|{gene_symbol}", seq))
        per_family[family] += 1

    config.amr_sequences_path.parent.mkdir(parents=True, exist_ok=True)
    with open(config.amr_sequences_path, "w", encoding="utf-8") as out:
        for header, seq in selected:
            out.write(f">{header}\n{seq}\n")

    _log.info("curado: %d sequencias -> %s", len(selected), config.amr_sequences_path)
    for fam, n in per_family.items():
        _log.info("  %s: %d sequencia(s)", fam, n)
    faltando = [f for f, n in per_family.items() if n == 0]
    if faltando:
        _log.warning("familias SEM nenhuma sequencia: %s", ", ".join(faltando))


if __name__ == "__main__":
    download_amr_sequences()
