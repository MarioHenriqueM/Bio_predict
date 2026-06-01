from dataclasses import dataclass

@dataclass(frozen=True)
class BioConstants:
    # Limites de pH
    PH_MIN: float = 0.0
    PH_MAX: float = 14.0
    PH_NEUTRAL: float = 7.0

    # Estabilidade Genômica
    GC_MIN_PERCENT: float = 0.0
    GC_MAX_PERCENT: float = 100.0
    
    # Faixas Térmicas (°C)
    TEMP_MESOPHILIC_MIN: float = 20.0
    TEMP_MESOPHILIC_MAX: float = 45.0
    TEMP_THERMOPHILIC_MIN: float = 45.0
    
    # Tolerâncias de Erro para o Analisador
    PRECISION_ERROR_MARGIN: float = 0.05  # 5% de margem de erro permitida
    
    # Cinética
    STANDARD_ATMOSPHERIC_PRESSURE: float = 1.0  # atm

@dataclass(frozen=True)
class ModelSettings:
    RANDOM_SEED: int = 42
    TEST_SIZE: float = 0.2
    N_ESTIMATORS: int = 100