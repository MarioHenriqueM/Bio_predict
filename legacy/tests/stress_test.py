import sys
import os
import random
import matplotlib.pyplot as plt
import seaborn as sns

# Ajuste de caminho para importar do src
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from src.models.bacteria import Bacteria, GramType, BacterialShape
from ml.predictor import ResistancePredictor

def run_stress_test(n_iterations=100):
    predictor = ResistancePredictor()
    if predictor.model is None:
        raise RuntimeError('Modelo não encontrado. Execute ml/train.py para gerar o modelo primeiro.')

    risks = []

    print(f"Iniciando Stress Test com {n_iterations} amostras...")

    for i in range(n_iterations):
        # Gerando dados totalmente aleatórios (caos controlado)
        temp_bacteria = Bacteria(
            name=f"Test_{i}",
            gram=random.choice(list(GramType)),
            shape=random.choice(list(BacterialShape)),
            avg_temperature=random.uniform(10, 90),
            ph_optimal=random.uniform(1, 12),
            gc_content=random.uniform(20, 80)
        )
        
        risk = predictor.predict_probability(temp_bacteria)
        risks.append(risk)

    # Gerar o Gráfico de Distribuição
    plt.figure(figsize=(10, 6))
    sns.histplot(risks, kde=True, color='teal', bins=20)
    plt.title(f"Distribuição de Risco de Resistência ({n_iterations} Amostras)")
    plt.xlabel("Probabilidade de Resistência (%)")
    plt.ylabel("Frequência de Ocorrência")
    
    # Linhas de referência
    plt.axvline(50, color='red', linestyle='--', label='Limiar de Incerteza')
    plt.legend()
    
    # Salvar resultado
    output_path = os.path.join(os.path.dirname(__file__), 'stress_test_results.png')
    plt.savefig(output_path)
    print(f"Gráfico gerado em: {output_path}")
    plt.show()

if __name__ == "__main__":
    run_stress_test(100)