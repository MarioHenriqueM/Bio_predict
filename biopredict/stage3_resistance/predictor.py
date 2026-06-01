"""Estágio 3b — predição de resistência por antibiótico.

Converte os genes AMR detectados (Estágio 3a) num veredito R/S por
antibiótico, por **regra de conhecimento**: um gene de resistência adquirido
presente que comprometa o antibiótico → Resistente; nenhum → Sensível, no
sentido de "sem gene de resistência adquirido detectado".

Não há ML — a relação gene→antibiótico vem de `amr_genes.yaml`, curada de
conhecimento estabelecido. É a abordagem das ferramentas de produção
(ResFinder, AMRFinderPlus). A `probability` de um veredito Resistente reflete
a confiança da detecção do gene (o containment), não uma probabilidade
estatística de modelo.
"""

from __future__ import annotations

import yaml

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import (
    AMRGeneHit,
    ChromosomalMutation,
    Phenotype,
    ResistanceCall,
)

_log = get_logger("stage3.predictor")


class ResistancePredictor:
    """Prediz resistência por antibiótico a partir dos genes AMR detectados."""

    def __init__(self, config: Config) -> None:
        self.config = config
        self.warnings: list[str] = []
        self.antibiotics = self._load_antibiotics()

    def _load_antibiotics(self) -> list[str]:
        """Lê o catálogo de antibióticos de `antibiotics.yaml`."""
        path = self.config.antibiotics_path
        if not path.is_file():
            _log.error("catálogo de antibióticos ausente: %s", path)
            return []
        with open(path, encoding="utf-8") as f:
            data = yaml.safe_load(f) or {}
        names = [a["name"] for a in data.get("antibiotics", []) if "name" in a]
        _log.info("catálogo de antibióticos: %d itens", len(names))
        return names

    def predict(
        self,
        hits: list[AMRGeneHit],
        mutations: list[ChromosomalMutation],
        species: str | None,
    ) -> list[ResistanceCall]:
        """Prediz o fenótipo (R/S) para cada antibiótico do catálogo.

        Regra de conhecimento com **duas fontes de evidência paralelas**:
        - genes AMR adquiridos detectados (Estágio 3a, opcionalmente
          confirmados por BLAST no 3a');
        - mutações cromossômicas catalogadas (Estágio 3c, Fase 7).

        Se alguma das fontes aponta um gene/mutação que afeta o antibiótico
        -> **Resistente**, com `probability` = melhor evidência entre as
        duas (containment do gene ou identidade do HSP da mutação). Senão
        -> **Sensível** (`probability` 0.0). "Sensível" continua significando
        "nenhuma evidência conhecida detectada" — não exclui resistência por
        mecanismo fora dos bancos (ver disclaimer).

        `species` ainda não é usado para resistência intrínseca (evolução
        futura); mantido para a estabilidade do contrato.
        """
        self.warnings = []
        if not self.antibiotics:
            self.warnings.append(
                "Estágio 3: catálogo de antibióticos vazio — verifique "
                "data/reference/antibiotics.yaml."
            )

        # Se a confirmação por BLAST rodou em algum hit, ela é autoritativa:
        # considera apenas os hits confirmados. Quando nenhum hit foi avaliado
        # (todos com `confirmed_by_blast=None`), opera no modo Fase 4 (usa
        # todos). Hits com `confirmed_by_blast=False` são descartados aqui.
        if any(h.confirmed_by_blast is not None for h in hits):
            hits = [h for h in hits if h.confirmed_by_blast]

        calls: list[ResistanceCall] = []
        for antibiotic in self.antibiotics:
            sup_genes = [h for h in hits if antibiotic in h.affects]
            sup_muts = [m for m in mutations if antibiotic in m.affects]
            if sup_genes or sup_muts:
                phenotype = Phenotype.RESISTANT
                gene_p = max((h.containment for h in sup_genes), default=0.0)
                mut_p = max((m.evidence_score for m in sup_muts), default=0.0)
                probability = max(gene_p, mut_p)
            else:
                phenotype = Phenotype.SUSCEPTIBLE
                probability = 0.0
            calls.append(
                ResistanceCall(
                    antibiotic=antibiotic,
                    phenotype=phenotype,
                    probability=probability,
                    supporting_genes=[h.gene_family for h in sup_genes],
                    supporting_mutations=[f"{m.gene}:{m.change}" for m in sup_muts],
                )
            )
        return calls
