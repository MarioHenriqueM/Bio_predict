"""Estágio 3a — detecção de genes AMR adquiridos por containment de k-mer.

Carrega o banco de sequências de referência
(`data/reference/amr_sequences.fasta`, gerado pelo downloader) e detecta os
genes num genoma pela fração de k-mers do gene presente no genoma — o
*containment*. Sem o banco, `detect()` devolve [] e registra um aviso.

Estratégia de desempenho: em vez de materializar o conjunto de k-mers do
genoma inteiro (~5 milhões para k=15, centenas de MB), pré-computa o conjunto
de k-mers de referência (nas duas orientações, ~300 mil) e varre o genoma
filtrando contra ele — só os k-mers que casam são canonicalizados.
"""

from __future__ import annotations

import yaml
from Bio import SeqIO

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import AMRGeneHit, GenomeInput
from biopredict.genomics.kmers import canonical_kmer, kmer_set, reverse_complement

_log = get_logger("stage3.amr_detector")


class AMRGeneDetector:
    """Detecta genes AMR adquiridos por containment de k-mer."""

    def __init__(self, config: Config) -> None:
        self.config = config
        self.warnings: list[str] = []
        self.k = config.kmer_size_amr
        self.threshold = config.amr_containment_threshold
        self._affects = self._load_affects()
        # (família, alelo, k-mers canônicos do gene)
        self._genes: list[tuple[str, str, set[str]]] = []
        # k-mers de referência nas duas orientações — filtro rápido da varredura
        self._ref_both: set[str] = set()
        self._load_references()

    def _load_affects(self) -> dict[str, list[str]]:
        """Lê `amr_genes.yaml` -> {família: [antibióticos afetados]}."""
        path = self.config.amr_genes_path
        if not path.is_file():
            return {}
        with open(path, encoding="utf-8") as f:
            data = yaml.safe_load(f) or {}
        return {
            fam: info.get("affects", []) for fam, info in data.get("genes", {}).items()
        }

    def _load_references(self) -> None:
        """Carrega `amr_sequences.fasta` e pré-computa os k-mers de referência."""
        path = self.config.amr_sequences_path
        if not path.is_file():
            _log.warning("banco de sequências AMR ausente: %s", path)
            return
        ref_canon: set[str] = set()
        for record in SeqIO.parse(str(path), "fasta"):
            family = record.id.split("|")[0]
            kset = kmer_set(str(record.seq).upper(), self.k)
            if not kset:
                continue
            self._genes.append((family, record.id, kset))
            ref_canon |= kset
        self._ref_both = ref_canon | {reverse_complement(x) for x in ref_canon}
        _log.info(
            "banco AMR: %d sequencias de referencia, %d k-mers canonicos",
            len(self._genes),
            len(ref_canon),
        )

    def detect(self, genome: GenomeInput) -> list[AMRGeneHit]:
        """Detecta genes AMR no genoma. Sem o banco de referência, devolve []."""
        self.warnings = []
        if not self._genes:
            self.warnings.append(
                "Estágio 3: banco de sequências AMR não disponível — execute "
                "`python -m biopredict.stage3_resistance.download`. Nenhum gene "
                "de resistência foi buscado."
            )
            return []

        k = self.k
        # Varre o genoma e coleta apenas os k-mers que casam com a referência.
        seen_raw: set[str] = set()
        for contig in genome.sequences:
            limit = len(contig) - k + 1
            if limit > 0:
                seen_raw |= self._ref_both.intersection(
                    contig[i : i + k] for i in range(limit)
                )
        seen = {canonical_kmer(km) for km in seen_raw}

        # Containment por família — o melhor entre as variantes/alelos.
        best: dict[str, float] = {}
        for family, _allele, kset in self._genes:
            containment = len(kset & seen) / len(kset)
            if containment > best.get(family, 0.0):
                best[family] = containment

        hits: list[AMRGeneHit] = []
        for family in sorted(best):
            if best[family] >= self.threshold:
                hits.append(
                    AMRGeneHit(
                        gene_family=family,
                        containment=round(best[family], 4),
                        affects=self._affects.get(family, []),
                    )
                )
        return hits
