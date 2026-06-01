from enum import Enum
from dataclasses import dataclass, field
from typing import List, Optional
from config.constants import BioConstants

class GramType(Enum):
    POSITIVE = "Gram-Positiva"
    NEGATIVE = "Gram-Negativa"
    VARIABLE = "Gram-Variável"
    NON_REACTIVE = "Não Reativa"

class BacterialShape(Enum):
    COCCUS = "Coco"
    BACILLUS = "Bacilo"
    SPIRILLUM = "Espirilo"
    VIBRIO = "Vibrião"

@dataclass
class Bacteria:
    name: str
    gram: GramType
    shape: BacterialShape
    avg_temperature: float  # em °C
    ph_optimal: float
    gc_content: Optional[float] = None  # Estabilidade do DNA
    is_pathogenic: bool = False
    antibiotic_resistance: List[str] = field(default_factory=list)

    def __post_init__(self):
        """Validação de integridade científica logo após a criação."""
        if not (BioConstants.PH_MIN <= self.ph_optimal <= BioConstants.PH_MAX):
            raise ValueError(f"pH {self.ph_optimal} fora dos limites físicos ({BioConstants.PH_MIN}-{BioConstants.PH_MAX}).")

        if self.gc_content is not None and not (BioConstants.GC_MIN_PERCENT <= self.gc_content <= BioConstants.GC_MAX_PERCENT):
            raise ValueError(f"O conteúdo GC deve ser uma porcentagem ({BioConstants.GC_MIN_PERCENT}-{BioConstants.GC_MAX_PERCENT}).")