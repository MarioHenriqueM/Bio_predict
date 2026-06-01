"""Classe BacteriaClassifier: prediz Gram e Shape a partir de (temp, pH, GC).

Classes possiveis sao restritas aos valores que apareceram no treino
(ver classifier_metadata.json):
    gram  -> Gram-Positiva, Gram-Negativa
    shape -> Coco, Bacilo, Espirilo

Gram-Variavel, Nao-Reativa e Vibriao nunca serao preditos porque nao
existem no dataset sintetico atual (data/mp.py).
"""

import json
import os
from typing import Optional

import joblib
import pandas as pd


class BacteriaClassifier:
    FEATURES = ['avg_temperature', 'ph_optimal', 'gc_content']

    def __init__(self, artifacts_dir: Optional[str] = None):
        base = artifacts_dir or os.path.join(
            os.path.dirname(os.path.abspath(__file__)), 'artifacts'
        )
        gram_path = os.path.join(base, 'gram_classifier.pkl')
        shape_path = os.path.join(base, 'shape_classifier.pkl')
        meta_path = os.path.join(base, 'classifier_metadata.json')

        for p in (gram_path, shape_path, meta_path):
            if not os.path.exists(p):
                raise FileNotFoundError(
                    f"Artefato ausente: {p}. "
                    "Rode `python -m ml.train_classifier` primeiro."
                )

        self.gram_model = joblib.load(gram_path)
        self.shape_model = joblib.load(shape_path)
        with open(meta_path, encoding='utf-8') as f:
            self.metadata = json.load(f)

    def _frame(self, avg_temperature: float, ph_optimal: float,
               gc_content: float) -> pd.DataFrame:
        return pd.DataFrame([{
            'avg_temperature': avg_temperature,
            'ph_optimal': ph_optimal,
            'gc_content': gc_content,
        }])[self.FEATURES]

    def predict(self, avg_temperature: float, ph_optimal: float,
                gc_content: float) -> dict:
        X = self._frame(avg_temperature, ph_optimal, gc_content)
        return {
            'gram': str(self.gram_model.predict(X)[0]),
            'shape': str(self.shape_model.predict(X)[0]),
        }

    def predict_proba(self, avg_temperature: float, ph_optimal: float,
                      gc_content: float) -> dict:
        X = self._frame(avg_temperature, ph_optimal, gc_content)
        gram_probs = self.gram_model.predict_proba(X)[0]
        shape_probs = self.shape_model.predict_proba(X)[0]
        return {
            'gram': {str(c): float(p)
                     for c, p in zip(self.gram_model.classes_, gram_probs)},
            'shape': {str(c): float(p)
                      for c, p in zip(self.shape_model.classes_, shape_probs)},
        }

    def predict_batch(self, df: pd.DataFrame) -> pd.DataFrame:
        X = df[self.FEATURES]
        out = df.copy()
        out['gram_pred'] = self.gram_model.predict(X)
        out['shape_pred'] = self.shape_model.predict(X)
        return out
