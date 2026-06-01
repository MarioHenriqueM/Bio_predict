import joblib
import pandas as pd
import os
import shap
from src.models.bacteria import Bacteria

class ResistancePredictor:
    def __init__(self):
        base_dir = os.path.dirname(os.path.abspath(__file__))
        model_path = os.path.join(base_dir, 'resistance_model.pkl')
        columns_path = os.path.join(base_dir, 'model_columns.pkl')

        if os.path.exists(model_path) and os.path.exists(columns_path):
            self.model = joblib.load(model_path)
            self.model_columns = joblib.load(columns_path)
        else:
            self.model = None
            self.model_columns = []
            print("[WARN] Modelo ou colunas de modelo não encontrados. Rode o treino primeiro.")

    def predict_with_xai(self, bacteria):
        # 1. Preparar entrada
        input_dict = {
            'avg_temperature': bacteria.avg_temperature,
            'ph_optimal': bacteria.ph_optimal,
            'gc_content': bacteria.gc_content or 0,
            f'gram_{bacteria.gram.value}': 1,
            f'shape_{bacteria.shape.value}': 1
        }
        df_input = pd.DataFrame([input_dict]).reindex(columns=self.model_columns, fill_value=0)

        # 2. Predição
        prob = self.model.predict_proba(df_input)[0][1] * 100

        # 3. Cálculo do SHAP (Explicabilidade Local)
        # Explica por que esta predição específica deu este valor
        shap_values = self.explainer.shap_values(df_input)
        
        # No Random Forest do sklearn, shap_values é uma lista [classe_0, classe_1]
        # Queremos a explicação para a classe 'Resistente' (índice 1)
        if isinstance(shap_values, list):
            actual_shap = shap_values[1][0]
        else:
            actual_shap = shap_values[0, :, 1] if len(shap_values.shape) > 2 else shap_values[0]

        # Criar um dicionário de influências: {Característica: Impacto}
        influences = dict(zip(self.model_columns, actual_shap))
        
        # Filtrar apenas os impactos significativos (positivos ou negativos)
        main_factors = sorted(influences.items(), key=lambda x: abs(x[1]), reverse=True)[:3]
        
        return round(prob, 2), main_factors
    
    def predict_with_explanation(self, bacteria):
        # 1. Preparar os dados (mesma lógica anterior)
        input_data = {
            'avg_temperature': bacteria.avg_temperature,
            'ph_optimal': bacteria.ph_optimal,
            'gc_content': bacteria.gc_content or 0,
            f'gram_{bacteria.gram.value}': 1,
            f'shape_{bacteria.shape.value}': 1
        }
        df_input = pd.DataFrame([input_data]).reindex(columns=self.model_columns, fill_value=0)

        # 2. Predição
        prob = self.model.predict_proba(df_input)[0][1] * 100

        # 3. Explicação Simples (Baseada na importância global do modelo)
        # Em um sistema real, usaríamos SHAP ou LIME para explicações locais precisas
        importances = self.model.feature_importances_
        feature_rank = sorted(zip(self.model_columns, importances), key=lambda x: x[1], reverse=True)
        
        # Pegamos a característica mais importante que estava presente nesta bactéria
        top_reason, impact = feature_rank[0]
        
        explanation = f"O fator determinante foi '{top_reason}' (impacto de {impact:.2%})."
        
        return round(prob, 2), explanation

    def predict_probability(self, bacteria: Bacteria) -> float:
        if not self.model:
            return 0.0

        # 1. Transformar o objeto Bacteria em um dicionário compatível
        input_data = {
            'avg_temperature': bacteria.avg_temperature,
            'ph_optimal': bacteria.ph_optimal,
            'gc_content': bacteria.gc_content or 0,
            f'gram_{bacteria.gram.value}': 1,
            f'shape_{bacteria.shape.value}': 1
        }

        # 2. Criar DataFrame e garantir que todas as colunas do treino existam
        df_input = pd.DataFrame([input_data])
        df_input = df_input.reindex(columns=self.model_columns, fill_value=0)

        # 3. Predição de Probabilidade
        # predict_proba retorna [prob_negativo, prob_positivo]
        prob = self.model.predict_proba(df_input)[0][1]
        return round(prob * 100, 2)