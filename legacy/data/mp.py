import pandas as pd
import random
import numpy as np
import os

def generate_biological_dataset(n_samples=5000):
    data = []
    
    for i in range(n_samples):
        # 1. Definir Arquétipo (Para não ser aleatório demais)
        archetype = random.choice(['Gram-Pos_Cocci', 'Gram-Neg_Bacilli', 'Extremophile'])
        
        if archetype == 'Gram-Pos_Cocci':
            gram = "Gram-Positiva"
            shape = "Coco"
            temp = random.uniform(30, 40)
            ph = random.uniform(6.0, 8.0)
            gc = random.uniform(30, 50)
            # Regra sintética: Gram+ Cocci têm 20% de chance de resistência base
            resistance_prob = 0.2
            
        elif archetype == 'Gram-Neg_Bacilli':
            gram = "Gram-Negativa"
            shape = "Bacilo"
            temp = random.uniform(25, 38)
            ph = random.uniform(5.5, 7.5)
            gc = random.uniform(45, 65)
            # Regra: Gram- Neg Bacilli costumam ser mais resistentes (60%)
            resistance_prob = 0.6
            
        else: # Extremófilos
            gram = random.choice(["Gram-Positiva", "Gram-Negativa"])
            shape = random.choice(["Bacilo", "Espirilo"])
            temp = random.uniform(60, 95) # Altas temperaturas
            ph = random.uniform(1.0, 4.0)  # Acidófilos
            gc = random.uniform(60, 80)    # DNA mais estável (alto GC)
            resistance_prob = 0.1

        # Introduzir correlação: Se GC for muito alto, aumentar levemente a resistência
        if gc > 70:
            resistance_prob += 0.15

        is_resistant = 1 if random.random() < resistance_prob else 0
        
        data.append({
            "name": f"Specimen_{i}",
            "gram": gram,
            "shape": shape,
            "avg_temperature": round(temp, 2),
            "ph_optimal": round(ph, 2),
            "gc_content": round(gc, 2),
            "is_resistant": is_resistant
        })
    df = pd.DataFrame(data)

    # --- SOLUÇÃO PARA O ERRO ---
    # 1. Descobre onde este script (mp.py) está rodando
    script_dir = os.path.dirname(os.path.abspath(__file__)) 
    
    # 2. Define o caminho da pasta 'data' (subindo um nível ou na raiz do app)
    # Como o mp.py está em bio_predict_app/data, vamos garantir que ele salve lá mesmo
    target_dir = os.path.join(script_dir) 

    # 3. Se a pasta não existir (por algum milagre), ele cria
    if not os.path.exists(target_dir):
        os.makedirs(target_dir)

    # 4. Salva o arquivo com o caminho completo
    file_path = os.path.join(target_dir, 'training_data.csv')
    df.to_csv(file_path, index=False)
    
    print(f"✅ Dataset gerado com sucesso em: {file_path}")

if __name__ == "__main__":
    generate_biological_dataset(5000)