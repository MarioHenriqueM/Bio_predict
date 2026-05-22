"""Treina classificadores de Gram e Shape a partir de (temp, pH, GC).

Compara LogisticRegression, RandomForest e GradientBoosting via CV estratificada
(5 folds, F1-macro) e persiste o vencedor por target em ml/artifacts/.

Uso:
    python -m ml.train_classifier
"""

import json
import os

import joblib
import pandas as pd
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import classification_report, f1_score
from sklearn.model_selection import StratifiedKFold, cross_val_score, train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

FEATURES = ['avg_temperature', 'ph_optimal', 'gc_content']
TARGETS = ['gram', 'shape']
RANDOM_STATE = 42
CV_FOLDS = 5
TIE_BREAKER_ORDER = ['logreg', 'gb', 'rf']

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_PATH = os.path.join(BASE_DIR, '..', 'data', 'training_data.csv')
ARTIFACTS_DIR = os.path.join(BASE_DIR, 'artifacts')

CAVEAT = (
    "Dataset gerado por data/mp.py com arquetipos deterministicos; "
    "F1 alto reflete circularidade do gerador, nao generalizacao biologica."
)


def build_candidates() -> dict:
    return {
        'logreg': Pipeline([
            ('scaler', StandardScaler()),
            ('clf', LogisticRegression(
                max_iter=1000,
                class_weight='balanced',
                random_state=RANDOM_STATE,
            )),
        ]),
        'rf': RandomForestClassifier(
            n_estimators=300,
            class_weight='balanced',
            random_state=RANDOM_STATE,
            n_jobs=-1,
        ),
        'gb': GradientBoostingClassifier(random_state=RANDOM_STATE),
    }


def _select_winner(cv_scores: dict) -> str:
    best_mean = max(info['cv_f1_macro_mean'] for info in cv_scores.values())
    tied = [name for name, info in cv_scores.items()
            if info['cv_f1_macro_mean'] == best_mean]
    for preferred in TIE_BREAKER_ORDER:
        if preferred in tied:
            return preferred
    return tied[0]


def train_target(target_name: str, df: pd.DataFrame):
    X = df[FEATURES]
    y = df[target_name]

    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.2, stratify=y, random_state=RANDOM_STATE,
    )

    cv = StratifiedKFold(n_splits=CV_FOLDS, shuffle=True, random_state=RANDOM_STATE)
    candidates = build_candidates()
    cv_scores = {}

    for name, estimator in candidates.items():
        scores = cross_val_score(
            estimator, X_train, y_train,
            cv=cv, scoring='f1_macro', n_jobs=-1,
        )
        cv_scores[name] = {
            'cv_f1_macro_mean': float(scores.mean()),
            'cv_f1_macro_std': float(scores.std()),
        }

    winner_name = _select_winner(cv_scores)
    winner = candidates[winner_name]
    winner.fit(X_train, y_train)

    y_pred = winner.predict(X_test)
    holdout_f1 = float(f1_score(y_test, y_pred, average='macro'))
    report = classification_report(y_test, y_pred, zero_division=0)

    classes = winner.classes_.tolist() if hasattr(winner, 'classes_') else \
        winner.named_steps['clf'].classes_.tolist()

    info = {
        'model': winner_name,
        'classes': classes,
        'cv_f1_macro': cv_scores,
        'holdout_f1_macro': holdout_f1,
        'holdout_report': report,
    }
    return winner, info


def _print_summary(target: str, info: dict) -> None:
    print(f"\n{'=' * 60}")
    print(f"TARGET: {target}")
    print('=' * 60)
    print(f"{'Modelo':<10} {'F1-macro (CV)':>20} {'Desvio':>10}")
    print('-' * 60)
    for name, scores in info['cv_f1_macro'].items():
        marker = ' <- escolhido' if name == info['model'] else ''
        print(f"{name:<10} {scores['cv_f1_macro_mean']:>20.4f} "
              f"{scores['cv_f1_macro_std']:>10.4f}{marker}")
    print(f"\nHold-out F1-macro: {info['holdout_f1_macro']:.4f}")
    print(f"Classes: {info['classes']}")
    print("\nRelatorio de classificacao (hold-out):")
    print(info['holdout_report'])


def main() -> None:
    if not os.path.exists(DATA_PATH):
        raise FileNotFoundError(
            f"Dataset nao encontrado em {DATA_PATH}. "
            "Rode `python data/mp.py` para gera-lo."
        )

    df = pd.read_csv(DATA_PATH)
    os.makedirs(ARTIFACTS_DIR, exist_ok=True)

    results = {}
    for target in TARGETS:
        pipeline, info = train_target(target, df)
        joblib.dump(pipeline, os.path.join(ARTIFACTS_DIR, f'{target}_classifier.pkl'))
        results[target] = info
        _print_summary(target, info)

    metadata = {
        'features': FEATURES,
        'random_state': RANDOM_STATE,
        'cv_folds': CV_FOLDS,
        'gram': {
            'model': results['gram']['model'],
            'classes': results['gram']['classes'],
            'cv_f1_macro': results['gram']['cv_f1_macro'],
            'holdout_f1_macro': results['gram']['holdout_f1_macro'],
        },
        'shape': {
            'model': results['shape']['model'],
            'classes': results['shape']['classes'],
            'cv_f1_macro': results['shape']['cv_f1_macro'],
            'holdout_f1_macro': results['shape']['holdout_f1_macro'],
        },
        'caveat': CAVEAT,
    }
    with open(os.path.join(ARTIFACTS_DIR, 'classifier_metadata.json'),
              'w', encoding='utf-8') as f:
        json.dump(metadata, f, indent=2, ensure_ascii=False)

    print(f"\n{'=' * 60}")
    print("Artefatos salvos em:", ARTIFACTS_DIR)
    print('=' * 60)
    print(f"AVISO: {CAVEAT}")


if __name__ == '__main__':
    main()
