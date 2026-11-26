
import json
import time
from pathlib import Path
from dataclasses import dataclass, asdict

# Lista simplificada de etapas principales para mostrar en el checklist
PIPELINE_STAGES = [
    "Verificación de entradas",
    "Procedencia",
    "Preprocesado",
    "QC termodinámico",
    "QC estructural",
    "Sitio del metal",
    "QC del boost",
    "Dinámica global",
    "Clustering",
    "Convergencia",
    "Detección de bolsillos",
    "Dinámica de bolsillos",
    "Hidratación",
    "Estructuras representativas",
    "Reponderación",
    "Figuras",
    "Tablas",
    "Informes"
]

@dataclass
class PipelineState:
    system: str = "No asignado"
    stage: str = "Iniciando..."
    progress: str = "0%"
    details: str = ""
    last_updated: float = 0.0

class StateTracker:
    _instance = None

    def __new__(cls, *args, **kwargs):
        if not cls._instance:
            cls._instance = super(StateTracker, cls).__new__(cls)
            cls._instance.filepath = None
            cls._instance.state = PipelineState()
            cls._instance.current_stage_idx = -1
        return cls._instance

    def set_filepath(self, filepath: Path | str):
        self.filepath = Path(filepath)
        self.filepath.parent.mkdir(parents=True, exist_ok=True)
        self._dump()

    def _match_stage(self, stage: str):
        # Intentar hacer match del stage actual con la lista global para mover el check
        s_lower = stage.lower()
        for i, s in enumerate(PIPELINE_STAGES):
            # Si el texto de la etapa actual contiene la palabra clave
            # (ej: "14. Detección de bolsillos" contiene "detección de bolsillos")
            if s.lower() in s_lower or s_lower in s.lower():
                self.current_stage_idx = max(self.current_stage_idx, i)
                break

    def update(self, system=None, stage=None, progress=None, details=None):
        if system is not None: self.state.system = system
        if stage is not None: 
            self.state.stage = stage
            self._match_stage(stage)
        if progress is not None: self.state.progress = progress
        if details is not None: self.state.details = details
        
        # Si se completó un progreso, limpiar el 100% viejo si cambiamos de tarea pero no reportamos
        if stage and not progress:
            self.state.progress = "0%"
            
        self.state.last_updated = time.time()
        self._dump()
        
    def _dump(self):
        if not self.filepath:
            return
        try:
            with open(self.filepath, "w", encoding="utf-8") as f:
                json.dump(asdict(self.state), f, indent=2, ensure_ascii=False)
        except Exception:
            pass

    def get_summary(self) -> str:
        s = self.state
        elapsed = time.time() - s.last_updated
        if elapsed < 60:
            t_str = "hace unos segundos"
        else:
            t_str = f"hace {int(elapsed//60)} min"
            
        checklist = ""
        for i, st in enumerate(PIPELINE_STAGES):
            if i < self.current_stage_idx:
                checklist += f"✅ {st}\n"
            elif i == self.current_stage_idx:
                checklist += f"⏳ *{st}*  `{s.progress}`\n"
            else:
                checklist += f"⬛ {st}\n"
                
        return (
            f"📊 *Sistema:* {s.system}\n"
            f"⏱️ _Actualizado {t_str}_\n\n"
            f"*{s.stage}*\n"
            f"_{s.details}_\n\n"
            f"{checklist}"
        )
tracker = StateTracker()
