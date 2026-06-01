import pandas as pd
import os
import joblib
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score, confusion_matrix, classification_report

def train_and_evaluate():
    # 1. Caminhos Dinâmicos (evitando o erro anterior)
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data_path = os.path.join(base_dir, '../data/training_data.csv')
    model_path = os.path.join(base_dir, 'resistance_model.pkl')

    if not os.path.exists(data_path):
        print("❌ Arquivo de treino não encontrado! Gere o dataset primeiro.")
        return

    # 2. Carregar e Preparar Dados
    df = pd.read_csv(data_path)
    
    # Transformamos dados categóricos (Texto) em Numéricos (Dummies)
    # A IA só entende números (Álgebra Linear na veia!)
    X = pd.get_dummies(df[['gram', 'shape', 'avg_temperature', 'ph_optimal', 'gc_content']])
    y = df['is_resistant']

    # 3. Divisão Treino/Teste
    # Reservamos 20% dos dados para que a IA nunca os tenha visto antes
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)

    # 4. Treinamento
    model = RandomForestClassifier(n_estimators=100, random_state=42)
    model.fit(X_train, y_train)

    # 5. Avaliação de Precisão
    predictions = model.predict(X_test)
    accuracy = accuracy_score(y_test, predictions)
    
    print("\n" + "="*30)
    print("RESULTADO DO TREINAMENTO")
    print(f"Acurácia Geral: {accuracy:.2%}")
    print("="*30)
    
    # Matriz de Confusão
    # Mostra: [Verdadeiros Negativos, Falsos Positivos]
    #         [Falsos Negativos, Verdadeiros Positivos]
    cm = confusion_matrix(y_test, predictions)
    print("\nMatriz de Confusão:")
    print(cm)
    
    print("\nRelatório de Classificação:")
    print(classification_report(y_test, predictions))

    # 6. Salvar o modelo
    joblib.dump(model, model_path)
    print(f"\nModelo salvo em: {model_path}")
    joblib.dump(X.columns.tolist(), os.path.join(base_dir, 'model_columns.pkl'))

if __name__ == "__main__":
    train_and_evaluate()