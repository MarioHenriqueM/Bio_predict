import math
from src.models.bacteria import Bacteria
from config.constants import BioConstants

class BioAnalyzer:
    @staticmethod
    def calculate_doubling_time(initial_count: int, final_count: int, time_interval: float) -> float:
        """
        Calcula o tempo de geração (g).
        Fórmula: g = t / n, onde n = (log10(N) - log10(N0)) / log10(2)
        """
        if initial_count <= 0 or final_count <= initial_count:
            return 0.0
        
        n_generations = (math.log10(final_count) - math.log10(initial_count)) / math.log10(2)
        generation_time = time_interval / n_generations
        return round(generation_time, 2)
    
    def check_thermal_stability(self, current_temp: float, bacteria_temp: float):
    # Usa a margem de erro da config para definir a zona de tolerância
        tolerance = bacteria_temp * BioConstants.PRECISION_ERROR_MARGIN
        if abs(current_temp - bacteria_temp) <= tolerance:
            return "Estável"
        return "Instável"

    @staticmethod
    def predict_growth_phase(current_temp: float, bacteria: Bacteria) -> str:
        """
        Analisa se a temperatura atual é propícia para a fase Log (crescimento exponencial).
        """
        temp_diff = abs(current_temp - bacteria.avg_temperature)
        
        if temp_diff <= 2:
            return "Fase Log (Crescimento Otimizado)"
        elif temp_diff <= 10:
            return "Fase Estacionária (Estresse Térmico)"
        else:
            return "Fase de Morte ou Latência Crítica"

    @staticmethod
    def calculate_dna_stability(gc_content: float) -> str:
        """
        A estabilidade térmica do DNA é proporcional ao conteúdo GC.
        Pares G-C têm 3 pontes de hidrogênio, A-T apenas 2.
        """
        if gc_content > 60:
            return "Alta Estabilidade (Extremófilos prováveis)"
        elif gc_content < 30:
            return "Baixa Estabilidade (Ambientes controlados)"
        return "Estabilidade Padrão"