"""
Ventanas de decision en el terminal usando Rich.
"""
from __future__ import annotations
from mdcryptic.state import tracker

import sys
try:
    import readline
except ImportError:
    pass
from typing import Any, Callable, Sequence
from rich.console import Console
from rich.panel import Panel
from rich.prompt import Prompt, Confirm, FloatPrompt, IntPrompt

from .util import BOLD, CYA, DIM, GRN, OFF, RED, WRAP, YEL, para, rule

console = Console()

class Interaction:
    def __init__(self, assume_yes: bool = False, log=None):
        self.tty = sys.stdin.isatty() and sys.stdout.isatty()
        self.assume_yes = assume_yes or not self.tty
        self.log = log
        self.decisions: list[dict] = []

    def _record(self, question: str, answer: Any, interactive: bool, why: str = ""):
        self.decisions.append({
            "question": question, "answer": answer,
            "interactive": interactive, "note": why,
        })
        if self.log:
            tag = "elegido" if interactive else "por defecto"
            self.log.detail(f"decision [{tag}]: {question} -> {answer}")

    def banner(self, title: str, body: str = ""):
        console.print()
        console.print(Panel(body if body else " ", title=f"[bold cyan]{title}[/]", border_style="cyan"))

    def note(self, text: str):
        console.print(f"  [dim]{text}[/dim]")

    def confirm(self, question: str, default: bool = True, why: str = "") -> bool:
        if self.assume_yes:
            self._record(question, default, False, why or "modo no interactivo")
            return default
        try:
            console.print(f"[bold]{question}[/]")
            opts = " [Y/n]: " if default else " [y/N]: "
            while True:
                ans = input(opts).strip().lower()
                if not ans:
                    ans_bool = default
                    break
                if ans in ('y', 'yes', 's', 'si', 'sí'):
                    ans_bool = True
                    break
                if ans in ('n', 'no'):
                    ans_bool = False
                    break
            self._record(question, ans_bool, True)
            return ans_bool
        except (EOFError, KeyboardInterrupt):
            console.print()
            self._record(question, default, False, "interrumpido")
            return default

    def ask_str(self, question: str, default: str = "", why: str = "") -> str:
        if self.assume_yes:
            self._record(question, default, False, why or "modo no interactivo")
            return default
        try:
            # Imprimir la pregunta con rich y usar input nativo para el cursor
            console.print(f"[bold]{question}[/]")
            prompt_str = f" [{default}]: " if default else " > "
            ans = input(prompt_str).strip()
            if not ans and default:
                ans = default
            self._record(question, ans, True)
            return ans
        except (EOFError, KeyboardInterrupt):
            console.print()
            self._record(question, default, False, "interrumpido")
            return default

    def ask_path(self, question: str, default: str = "", must_exist: bool = True, why: str = "") -> str:
        import os
        while True:
            ans = self.ask_str(question, default, why)
            if not must_exist or os.path.exists(ans):
                return ans
            console.print(f"  [yellow]La ruta no existe: {ans}[/]")
            if self.assume_yes:
                return ans

    def ask_float(self, question: str, default: float, unit: str = "",
                  lo: float | None = None, hi: float | None = None, why: str = "") -> float:
        if self.assume_yes:
            self._record(question, default, False, why or "modo no interactivo")
            return default
        
        q = f"{question} {unit}".strip()
        while True:
            raw = self.ask_str(q, str(default), why)
            try:
                ans = float(raw)
            except ValueError:
                console.print(f"  [yellow]'{raw}' no es un número válido.[/]")
                continue
                
            if lo is not None and ans < lo:
                console.print(f"  [yellow]Tiene que ser >= {lo}[/]")
                continue
            if hi is not None and ans > hi:
                console.print(f"  [yellow]Tiene que ser <= {hi}[/]")
                continue
            
            # self.ask_str ya registra, asi que no duplicamos el record principal
            return ans

    def ask_int(self, question: str, default: int, lo: int | None = None,
                hi: int | None = None, why: str = "") -> int:
        if self.assume_yes:
            self._record(question, default, False, why or "modo no interactivo")
            return default
        while True:
            raw = self.ask_str(question, str(default), why)
            try:
                ans = int(raw)
            except ValueError:
                console.print(f"  [yellow]'{raw}' no es un entero válido.[/]")
                continue
                
            if lo is not None and ans < lo:
                console.print(f"  [yellow]Tiene que ser >= {lo}[/]")
                continue
            if hi is not None and ans > hi:
                console.print(f"  [yellow]Tiene que ser <= {hi}[/]")
                continue
            
            return ans

    def choose(self, question: str, options: Sequence[tuple[str, str]],
               default: int = 0, why: str = "") -> str:
        keys = [k for k, _ in options]
        if self.assume_yes:
            self._record(question, keys[default], False, why or "modo no interactivo")
            return keys[default]
            
        console.print()
        console.print(f"[bold]{question}[/]")
        for i, (k, desc) in enumerate(options, 1):
            mark = " [dim](por defecto)[/]" if i - 1 == default else ""
            console.print(f"    [bold cyan]{i}[/]) {k}{mark}")
            if desc:
                console.print(f"       [dim]{desc}[/]")
                
        choices = [str(i) for i in range(1, len(options) + 1)]
        try:
            while True:
                console.print("  Elige una opción", end="")
                raw = input(f" [{default + 1}]: ").strip()
                if not raw:
                    raw = str(default + 1)
                if raw in choices:
                    break
            k = keys[int(raw) - 1]
            self._record(question, k, True)
            return k
        except (EOFError, KeyboardInterrupt):
            console.print()
            self._record(question, keys[default], False, "interrumpido")
            return keys[default]

    def multiselect(self, question: str, options: Sequence[tuple[str, str, bool]], why: str = "") -> list[str]:
        # Simple placeholder port to not break things
        # (Rich multiselect is tricky without bullet library, we fallback to Prompt)
        state = {k: bool(on) for k, _, on in options}
        keys = list(state)
        if self.assume_yes:
            sel = [k for k in keys if state[k]]
            self._record(question, sel, False, why or "modo no interactivo")
            return sel

        def render():
            console.print(f"\n[bold]{question}[/]")
            for i, (k, desc, _) in enumerate(options, 1):
                box = "[green]\\[x][/green]" if state[k] else "[dim]\\[ ][/dim]"
                console.print(f"    {box} [bold cyan]{i}[/]) {k}")
                if desc:
                    console.print(f"        [dim]{desc}[/]")
            console.print("  [dim]Escribe los números a ALTERNAR separados por espacio. Enter para aceptar.[/]")

        render()
        while True:
            try:
                raw = Prompt.ask("  > ", default="")
            except (EOFError, KeyboardInterrupt):
                console.print()
                break
            if raw == "":
                break
            for tok in raw.split():
                if tok.isdigit() and 1 <= int(tok) <= len(keys):
                    k = keys[int(tok) - 1]
                    state[k] = not state[k]
            render()

        sel = [k for k in keys if state[k]]
        self._record(question, sel, True)
        return sel

    def pause(self, msg: str = "Enter para continuar, Ctrl-C para abortar"):
        if self.assume_yes:
            return
        try:
            Prompt.ask(f"[dim]  {msg}[/]", default="")
        except (EOFError, KeyboardInterrupt):
            console.print()
            raise SystemExit("Abortado por el usuario.")

    def problem(self, code: str, title: str, evidence: dict, explanation: str,
                options: Sequence[tuple[str, str]], default: int = 0) -> str:
        console.print()
        console.print(Panel(f"{explanation}", title=f"[bold red]{code}  {title}[/]"))
        if evidence:
            for k, v in evidence.items():
                console.print(f"  {str(k).ljust(20)}  [bold]{v}[/]")
            console.print()
        return self.choose("¿Qué hago?", options, default=default)

class ProgressReporter:
    def __init__(self, total: int, desc: str = "", quiet: bool = False):
        self.total, self.desc, self.quiet = max(1, total), desc, quiet
        self.n = 0
        self._bar = None
        self._last_pct = -10
        if not quiet and sys.stdout.isatty():
            try:
                from tqdm import tqdm
                self._bar = tqdm(total=self.total, desc=desc, unit="fr", leave=False)
            except ImportError:
                self._bar = None

    def update(self, k: int = 1):
        self.n += k
        pct = int(100 * self.n / self.total)
        
        # Actualizar tracker silenciosamente cada vez o cada X% (lo hacemos cada update para que /estado sea preciso)
        tracker.update(progress=f"{pct}% ({self.n}/{self.total})")
        
        if self._bar is not None:
            self._bar.update(k)
            return
        if self.quiet: return
        
        if pct >= self._last_pct + 10:
            self._last_pct = pct
            console.print(f"    {self.desc}: {pct}% ({self.n}/{self.total})")

    def close(self):
        if self._bar is not None:
            self._bar.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()
