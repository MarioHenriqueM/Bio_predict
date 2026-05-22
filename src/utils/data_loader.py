import json
import os
from typing import List
from src.models.bacteria import Bacteria, GramType, BacterialShape

class DataLoader:
    @staticmethod
    def load_from_json(file_name: str) -> List[Bacteria]:
        """
        Lê um arquivo JSON da pasta /data e instancia objetos Bacteria.
        """
        # Caminho dinâmico para a pasta data na raiz do projeto
        base_path = os.path.dirname(os.path.abspath(__file__))
        data_path = os.path.join(base_path, "../../data", file_name)
        
        bacteria_list = []
        
        try:
            with open(data_path, 'r', encoding='utf-8') as file:
                items = json.load(file)
                
                for item in items:
                    # Mapeamento de strings para Enums para garantir integridade
                    b = Bacteria(
                        name=item['name'],
                        gram=GramType(item['gram']),
                        shape=BacterialShape(item['shape']),
                        avg_temperature=item['avg_temperature'],
                        ph_optimal=item['ph_optimal'],
                        gc_content=item.get('gc_content'),
                        is_pathogenic=item.get('is_pathogenic', False),
                        antibiotic_resistance=item.get('antibiotic_resistance', [])
                    )
                    bacteria_list.append(b)
            
            print(f"✅ {len(bacteria_list)} registros carregados com sucesso.")
            return bacteria_list

        except FileNotFoundError:
            print(f"❌ Erro: O arquivo {file_name} não foi encontrado na pasta /data.")
            return []
        except KeyError as e:
            print(f"❌ Erro de Schema: O campo {e} está faltando no JSON.")
            return []