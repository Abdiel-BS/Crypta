#!/usr/bin/env python3
"""
graphify — mapa consultable del proyecto, para humanos y agentes de IA.

    python graphify.py build              # PROJECT_MAP.md + project_graph.json
    python graphify.py query "consenso de bolsillos"
    python graphify.py query 10_figures --json

La lógica vive en mdcryptic/graphify.py; esto es solo el punto de entrada.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mdcryptic.graphify import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
