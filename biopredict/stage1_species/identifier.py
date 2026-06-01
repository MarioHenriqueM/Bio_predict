"""Estágio 1 — identificação de espécie por assinatura de k-mers.

Carrega o classificador treinado na Fase 3 (`models/species_classifier.pkl`)
e o metadata associado. Sem o modelo, `identify()` devolve um SpeciesCall
não-confiante e registra um aviso — falha honesta, nunca silenciosa.
"""

from __future__ import annotations

import json

import joblib
import numpy as np

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import GenomeInput, SpeciesCall
from biopredict.genomics.kmers import all_canonical_kmers
from biopredict.stage1_species.features import genome_to_feature_vector

_log = get_logger("stage1.identifier")


class SpeciesIdentifier:
    """Identifica a espécie de um genoma. Requer o modelo treinado (Fase 3)."""

    def __init__(self, config: Config) -> None:
        self.config = config
        self.warnings: list[str] = []
        self.model = None
        self.k = config.kmer_size_species
        self.threshold = config.species_confidence_threshold
        self._vocabulary: list[str] | None = None
        self._load()

    def _load(self) -> None:
        """Carrega o classificador e o metadata, se já tiverem sido gerados."""
        model_path = self.config.species_classifier_path
        if not model_path.is_file():
            _log.warning("classificador de espécie ausente: %s", model_path)
            return

        self.model = joblib.load(model_path)
        meta_path = self.config.species_metadata_path
        if meta_path.is_file():
            with open(meta_path, encoding="utf-8") as f:
                meta = json.load(f)
            self.k = meta.get("k", self.k)
            self.threshold = meta.get("rejection_threshold", self.threshold)
        # O vocabulário é determinístico em k — não precisa ser persistido.
        self._vocabulary = all_canonical_kmers(self.k)
        _log.info("classificador de espécie carregado (k=%d)", self.k)

    def identify(self, genome: GenomeInput) -> SpeciesCall:
        """Identifica a espécie do genoma.

        Sem modelo treinado, devolve SpeciesCall(None, 0.0, False) + aviso.
        Com modelo: escolhe a espécie de maior probabilidade; se essa
        probabilidade não superar o limiar de rejeição, reporta como
        desconhecida (None) — o genoma pode ser de uma espécie fora do
        conjunto fechado.
        """
        self.warnings = []

        if self.model is None or self._vocabulary is None:
            self.warnings.append(
                "Estágio 1: classificador de espécie não treinado — execute a "
                "Fase 3 (stage1_species/train.py). Espécie reportada como "
                "desconhecida."
            )
            return SpeciesCall(species=None, confidence=0.0, is_confident=False)

        if genome.total_length < self.config.min_genome_length:
            self.warnings.append(
                f"Estágio 1: genoma com apenas {genome.total_length} bp — curto "
                f"demais para identificação confiável (um genoma bacteriano tem "
                f"milhões de bp). Espécie reportada como desconhecida."
            )
            return SpeciesCall(species=None, confidence=0.0, is_confident=False)

        features = genome_to_feature_vector(genome, self.k, self._vocabulary)
        probs = self.model.predict_proba(np.asarray([features]))[0]
        best = int(np.argmax(probs))
        confidence = float(probs[best])
        species = str(self.model.classes_[best])

        if confidence < self.threshold:
            self.warnings.append(
                f"Estágio 1: confiança {confidence:.0%} abaixo do limiar de "
                f"{self.threshold:.0%} — espécie provavelmente fora do conjunto "
                f"conhecido (palpite mais próximo: {species})."
            )
            return SpeciesCall(species=None, confidence=confidence, is_confident=False)

        return SpeciesCall(species=species, confidence=confidence, is_confident=True)
