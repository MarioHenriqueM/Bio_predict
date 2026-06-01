"""Estágio 1 — treino do classificador de espécie por assinatura de k-mers.

Lê os genomas de `data/genomes/`, extrai o vetor de frequência de k-mers de
cada um, compara LogisticRegression e RandomForest por validação cruzada
estratificada, treina o vencedor e o avalia num hold-out de genomas não
vistos. Calibra o limiar de rejeição com genomas de espécies fora do conjunto.

Uso:
    python -m biopredict.stage1_species.train
"""

from __future__ import annotations

import json
from collections import Counter

import joblib
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, classification_report, confusion_matrix
from sklearn.model_selection import StratifiedKFold, cross_val_score, train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.genomics.fasta_io import FastaError, load_genome
from biopredict.genomics.kmers import all_canonical_kmers
from biopredict.stage1_species.features import genome_to_feature_vector

_log = get_logger("stage1.train")


def _load_dataset(genomes_dir, k, vocabulary):
    """Carrega `data/genomes/<especie>/*.fna` -> (X, y). Ignora `_outgroup`."""
    X, y = [], []
    for species_dir in sorted(p for p in genomes_dir.iterdir() if p.is_dir()):
        if species_dir.name.startswith("_"):
            continue
        species = species_dir.name.replace("_", " ")
        fastas = sorted(species_dir.glob("*.fna"))
        _log.info("%s: %d genoma(s)", species, len(fastas))
        for fasta in fastas:
            try:
                genome = load_genome(str(fasta))
            except FastaError as exc:
                _log.warning("ignorando %s: %s", fasta.name, exc)
                continue
            X.append(genome_to_feature_vector(genome, k, vocabulary))
            y.append(species)
    return X, y


def _outgroup_vectors(genomes_dir, k, vocabulary):
    """Vetores de k-mer dos genomas fora do conjunto (`_outgroup/`)."""
    outgroup_dir = genomes_dir / "_outgroup"
    vectors = []
    if outgroup_dir.is_dir():
        for fasta in sorted(outgroup_dir.rglob("*.fna")):
            try:
                genome = load_genome(str(fasta))
            except FastaError:
                continue
            vectors.append(genome_to_feature_vector(genome, k, vocabulary))
    return vectors


def _build_candidates(seed):
    """Modelos candidatos para o classificador de espécie."""
    return {
        "logreg": Pipeline(
            [
                ("scaler", StandardScaler()),
                ("clf", LogisticRegression(max_iter=2000, random_state=seed)),
            ]
        ),
        "rf": RandomForestClassifier(n_estimators=300, random_state=seed, n_jobs=-1),
    }


def train(config: Config | None = None) -> None:
    """Treina, avalia e persiste o classificador de espécie do Estágio 1."""
    config = config or Config()
    k = config.kmer_size_species
    seed = config.random_seed

    if not config.genomes_dir.is_dir():
        raise RuntimeError(
            "data/genomes/ não existe — rode "
            "`python -m biopredict.stage1_species.download` primeiro."
        )

    vocabulary = all_canonical_kmers(k)
    _log.info("vocabulario: %d k-mers canonicos (k=%d)", len(vocabulary), k)

    _log.info("carregando genomas e extraindo features...")
    X_list, y = _load_dataset(config.genomes_dir, k, vocabulary)
    if len(set(y)) < 2:
        raise RuntimeError("treino exige >=2 especies com genomas em data/genomes/.")
    X = np.asarray(X_list)
    _log.info("dataset: %d genomas, %d especies", len(X), len(set(y)))

    # Hold-out de genomas nao vistos, estratificado por especie.
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=config.test_size, stratify=y, random_state=seed
    )

    # CV estratificada — n_splits adaptado a menor classe do treino.
    n_splits = max(2, min(5, min(Counter(y_train).values())))
    cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)

    cv_results = {}
    for name, estimator in _build_candidates(seed).items():
        scores = cross_val_score(
            estimator, X_train, y_train, cv=cv, scoring="accuracy", n_jobs=-1
        )
        cv_results[name] = float(scores.mean())
        _log.info("CV %s: acuracia media %.4f", name, scores.mean())

    winner_name = max(cv_results, key=cv_results.get)
    winner = _build_candidates(seed)[winner_name]
    winner.fit(X_train, y_train)
    _log.info("modelo escolhido: %s", winner_name)

    # Avaliacao honesta no hold-out de genomas nao vistos.
    y_pred = winner.predict(X_test)
    accuracy = accuracy_score(y_test, y_pred)
    classes = sorted(set(y))
    cm = confusion_matrix(y_test, y_pred, labels=classes)

    print("\n" + "=" * 62)
    print(f"ESTAGIO 1 - classificador de especie  (modelo: {winner_name})")
    print("=" * 62)
    print(f"Acuracia em hold-out: {accuracy:.2%}  ({len(y_test)} genomas nao vistos)")
    print("\nMatriz de confusao (linha = verdadeiro, coluna = predito):")
    for i, cls in enumerate(classes):
        print(f"  {cls:<26} {cm[i]}")
    print("\nRelatorio de classificacao:")
    print(classification_report(y_test, y_pred, zero_division=0))

    # Calibracao do limiar de rejeicao.
    # Um bom limiar fica abaixo da confianca tipica dos genomas do conjunto
    # (hold-out) e acima da confianca dada a genomas de fora (outgroup).
    threshold = config.species_confidence_threshold
    holdout_min = float(winner.predict_proba(X_test).max(axis=1).min())
    outgroup = _outgroup_vectors(config.genomes_dir, k, vocabulary)
    print("\nCalibracao do limiar de rejeicao:")
    print(f"  confianca minima nos genomas do conjunto (hold-out): {holdout_min:.3f}")
    if outgroup:
        outgroup_max = float(
            winner.predict_proba(np.asarray(outgroup)).max(axis=1).max()
        )
        print(
            f"  confianca maxima dada a um genoma de fora (outgroup): "
            f"{outgroup_max:.3f}"
        )
        if outgroup_max < holdout_min:
            threshold = round((outgroup_max + holdout_min) / 2, 2)
            print(f"  -> ha separacao limpa; limiar calibrado = {threshold}")
        else:
            print(f"  -> sobreposicao; mantendo o limiar default = {threshold}")
            print("     (assinatura de k-mer nem sempre separa generos proximos)")
    else:
        print(f"  outgroup ausente; mantendo o limiar default = {threshold}")

    # Persistencia.
    config.models_dir.mkdir(parents=True, exist_ok=True)
    joblib.dump(winner, config.species_classifier_path)
    metadata = {
        "k": k,
        "classes": classes,
        "model": winner_name,
        "rejection_threshold": threshold,
        "holdout_accuracy": float(accuracy),
        "cv_accuracy": cv_results,
        "n_genomes": int(len(X)),
        "n_features": len(vocabulary),
    }
    with open(config.species_metadata_path, "w", encoding="utf-8") as f:
        json.dump(metadata, f, indent=2, ensure_ascii=False)

    print(f"\nModelo salvo: {config.species_classifier_path}")
    print(f"Metadata:     {config.species_metadata_path}")


if __name__ == "__main__":
    train()
