from dataclasses import dataclass
from typing import Dict

@dataclass
class MetabolicProfile:
    respiration_type: str  # Aeróbica, Anaeróbica, etc.
    carbon_source: str     # Glicose, Lactose, etc.
    produces_toxins: bool
    enzymes_present: Dict[str, bool]  # Ex: {"Catalase": True, "Oxidase": False}