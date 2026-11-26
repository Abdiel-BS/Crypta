import time
import requests
import threading
import queue
import json
import os
from pathlib import Path
from typing import Sequence
from rich.console import Console
from mdcryptic.interactive import Interaction
from mdcryptic.state import tracker

console = Console()

CREDENTIALS_FILE = Path.home() / ".config" / "mdcryptic" / "telegram.json"

def load_telegram_credentials() -> dict:
    CREDENTIALS_FILE.parent.mkdir(parents=True, exist_ok=True)
    if CREDENTIALS_FILE.exists():
        try:
            with open(CREDENTIALS_FILE, "r") as f:
                return json.load(f)
        except Exception:
            pass
    return {}

def save_telegram_credentials(creds: dict):
    CREDENTIALS_FILE.parent.mkdir(parents=True, exist_ok=True)
    try:
        with open(CREDENTIALS_FILE, "w") as f:
            json.dump(creds, f, indent=2)
    except Exception:
        pass

class TelegramInteraction(Interaction):
    def __init__(self, token: str | None = None, assume_yes: bool = False, log=None, system_name: str = ""):
        super().__init__(assume_yes=assume_yes, log=log)
        self.system_name = system_name
        
        # 1. Obtener Token persistente
        creds = load_telegram_credentials()
        self.token = token or os.environ.get("TELEGRAM_TOKEN") or creds.get("token")
        
        if not self.token:
            console.print("[bold yellow]No se detectó un Token de Telegram.[/bold yellow]")
            console.print("Crea un bot con @BotFather en Telegram si aún no tienes uno.")
            self.token = input("Introduce tu TELEGRAM_TOKEN: ").strip()
            if not self.token:
                console.print("[red]Token no válido. Abortando.[/red]")
                raise SystemExit(2)
            creds["token"] = self.token
            save_telegram_credentials(creds)
            console.print(f"[green]Token guardado permanentemente en {CREDENTIALS_FILE}[/green]")
            
        self.base_url = f"https://api.telegram.org/bot{self.token}"
        self.chat_id = creds.get("chat_id")
        self.last_update_id = 0
        self.reply_queue = queue.Queue()
        
        sys_tag = f"[{self.system_name}] " if self.system_name else ""
        
        if self.chat_id:
            console.print(f"[bold green]Telegram conectado con éxito al chat {self.chat_id} (recordado)[/]")
            self._send(f"🚀 {sys_tag}Sesión conectada con Cryptic Pipeline.\nEscribe /estado en cualquier momento para ver cómo va el cálculo.")
        else:
            console.print(f"[bold cyan]Telegram:[/] Esperando a que el usuario inicie el bot...")
            console.print(f"         Abre tu bot en el teléfono y envíale cualquier mensaje (ej. /start)")
            while not self.chat_id:
                try:
                    resp = requests.get(f"{self.base_url}/getUpdates", params={"offset": self.last_update_id, "timeout": 5}, timeout=10)
                    if resp.status_code == 200:
                        data = resp.json()
                        for item in data.get("result", []):
                            self.last_update_id = item["update_id"] + 1
                            if "message" in item:
                                self.chat_id = item["message"]["chat"]["id"]
                                creds["chat_id"] = self.chat_id
                                save_telegram_credentials(creds)
                                self._send(f"✅ {sys_tag}¡Conectado y chat recordado para futuros cálculos!\nEscribe /estado en cualquier momento.")
                                console.print(f"[bold green]Telegram conectado con éxito al chat {self.chat_id} (guardado para siempre)[/]")
                                break
                except Exception as e:
                    console.print(f"[red]Error contactando Telegram: {e}[/]")
                    time.sleep(2)
                time.sleep(1)

        # Iniciar hilo de polling en segundo plano
        self.poller = threading.Thread(target=self._poll_loop, daemon=True)
        self.poller.start()

    def _poll_loop(self):
        """Hilo en segundo plano que escucha a Telegram constantemente."""
        while True:
            try:
                resp = requests.get(f"{self.base_url}/getUpdates", params={"offset": self.last_update_id, "timeout": 30}, timeout=35)
                if resp.status_code == 200:
                    data = resp.json()
                    for item in data.get("result", []):
                        self.last_update_id = item["update_id"] + 1
                        if "message" in item and "text" in item["message"]:
                            # FILTRO DE SEGURIDAD: Solo aceptar mensajes de nuestro chat_id
                            sender_chat = item["message"]["chat"]["id"]
                            if sender_chat != self.chat_id:
                                continue
                                
                            txt = item["message"]["text"].strip()
                            if txt.lower() in ["/estado", "/status"]:
                                self._send(tracker.get_summary(), markdown=False)
                            else:
                                # Es una respuesta a una pregunta del driver, la encolamos
                                self.reply_queue.put(txt)
            except Exception:
                pass
            time.sleep(1)

    def _send(self, text: str, markdown: bool = False):
        if not self.chat_id: return
        sys_prefix = f"[{self.system_name}] " if self.system_name else ""
        payload = {"chat_id": self.chat_id, "text": f"{sys_prefix}{text}"}
        if markdown:
            payload["parse_mode"] = "Markdown"
        try:
            requests.post(f"{self.base_url}/sendMessage", json=payload, timeout=10)
        except Exception:
            pass

    def _wait_for_reply(self) -> tuple[str, str]:
        """Espera respuesta de la terminal O de Telegram."""
        import sys, select, queue, time
        while True:
            if sys.stdin.isatty():
                r, _, _ = select.select([sys.stdin], [], [], 0.15)
                if r:
                    line = sys.stdin.readline().strip("\n\r")
                    return ("terminal", line)
            
            try:
                msg = self.reply_queue.get_nowait()
                console.print(f"  [dim cyan]↳ Recibido de Telegram:[/] [bold]{msg}[/]")
                return ("telegram", msg)
            except queue.Empty:
                pass
            
            time.sleep(0.05)

    def banner(self, title: str, subtitle: str = ""):
        super().banner(title, subtitle)
        tracker.update(stage=title, details=subtitle, progress="Iniciando etapa")
        self._send(f"🚀 {title}\n{subtitle}")

    def note(self, text: str):
        super().note(text)
        self._send(f"ℹ️ {text}")

    def confirm(self, question: str, default: bool = True, why: str = "") -> bool:
        if self.assume_yes:
            return super().confirm(question, default, why)
        
        tracker.update(details=f"Esperando decisión: {question}")
        d_str = "S" if default else "N"
        opts = f" [S/n]: " if default else f" [s/N]: "
        console.print(f"[bold]{question}[/]{opts}", end="", highlight=False)
        
        keyboard = {
            "keyboard": [[{"text": "SÍ"}, {"text": "NO"}]],
            "one_time_keyboard": True,
            "resize_keyboard": True
        }
        requests.post(f"{self.base_url}/sendMessage", json={
            "chat_id": self.chat_id, 
            "text": f"❓ {question}\n(Responde SÍ/NO o usa los botones)",
            "reply_markup": keyboard
        })
        
        while True:
            origin, raw = self._wait_for_reply()
            ans = raw.strip().upper()
            if not ans:
                res = default
                if origin == "terminal":
                    console.print(f"  [dim]decision: {d_str} (por defecto)[/dim]")
                else:
                    self._send(f"Elegido por defecto: {d_str}")
                tracker.update(details="Continuando cálculo...")
                return res
                
            if ans in ["SÍ", "SI", "S", "Y", "YES"]:
                if origin == "terminal":
                    self._send("⌨️ Respondido SÍ desde la terminal.")
                tracker.update(details="Continuando cálculo...")
                return True
            elif ans in ["NO", "N"]:
                if origin == "terminal":
                    self._send("⌨️ Respondido NO desde la terminal.")
                tracker.update(details="Continuando cálculo...")
                return False
            else:
                msg_err = "Responde SÍ o NO."
                console.print(f"  [yellow]{msg_err}[/]")
                self._send(msg_err)

    def ask_str(self, question: str, default: str = "", why: str = "") -> str:
        if self.assume_yes: return super().ask_str(question, default, why)
        
        tracker.update(details=f"Esperando input: {question}")
        if default:
            console.print(f"[bold]{question}[/] [{default}]: ", end="")
            self._send(f"✏️ {question}\n(Envía '.' o vacío para usar por defecto: {default})")
        else:
            console.print(f"[bold]{question}[/]: ", end="")
            self._send(f"✏️ {question}")
            
        origin, raw = self._wait_for_reply()
        ans = raw.strip()
        tracker.update(details="Continuando cálculo...")
        
        if not ans or ans == ".":
            res = default
            if origin == "terminal":
                console.print(f"  [dim]decision: {default} (por defecto)[/dim]")
            else:
                self._send(f"Usando por defecto: {default}")
            return res
            
        if origin == "terminal":
            self._send(f"⌨️ Respondido desde terminal: {ans}")
        return ans

    def choose(self, question: str, options: Sequence[tuple[str, str]], default: int = 0, why: str = "") -> str:
        if self.assume_yes: return super().choose(question, options, default, why)
        
        keys = [k for k, _ in options]
        tracker.update(details=f"Esperando opción: {question}")
        
        # UI Terminal
        console.print()
        console.print(f"[bold]{question}[/]")
        for i, (k, desc) in enumerate(options, 1):
            mark = " [dim](por defecto)[/]" if i - 1 == default else ""
            console.print(f"    [bold cyan]{i}[/]) {k}{mark}")
            if desc: console.print(f"       [dim]{desc}[/]")
        console.print(f"  Elige una opción [{default + 1}]: ", end="")
        
        # UI Telegram
        text_tg = f"⚙️ {question}\n\n"
        for i, (k, desc) in enumerate(options, 1):
            text_tg += f"{i}) {k}\n   {desc}\n"
        text_tg += f"\nResponde con número (1-{len(options)}) o '.' para por defecto ({default + 1})."
        self._send(text_tg)
        
        while True:
            origin, raw = self._wait_for_reply()
            ans = raw.strip()
            if not ans or ans == ".":
                chosen = keys[default]
                if origin == "terminal":
                    console.print(f"  [dim]decision: {chosen} (por defecto)[/dim]")
                else:
                    self._send(f"Opción por defecto elegida: {chosen}")
                tracker.update(details="Continuando cálculo...")
                return chosen
                
            if ans.isdigit() and 1 <= int(ans) <= len(keys):
                chosen = keys[int(ans) - 1]
                if origin == "terminal":
                    self._send(f"⌨️ Elegido desde terminal: {chosen}")
                tracker.update(details="Continuando cálculo...")
                return chosen
                
            err = f"Opción inválida. Responde un número entre 1 y {len(options)}."
            console.print(f"  [yellow]{err}[/]")
            self._send(err)

    def multiselect(self, question: str, options: Sequence[tuple[str, str, bool]], why: str = "") -> list[str]:
        state = {k: bool(on) for k, _, on in options}
        keys = list(state)
        if self.assume_yes:
            return super().multiselect(question, options, why)
            
        tracker.update(details=f"Esperando multiselección: {question}")
        
        def render_terminal():
            console.print()
            console.print(f"[bold]{question}[/]")
            for i, (k, desc, _) in enumerate(options, 1):
                box = "[green]✓[/]" if state[k] else "[red]✗[/]"
                console.print(f"    [{box}] [bold]{i}[/]) {k}")
                if desc: console.print(f"        [dim]{desc}[/]")
            console.print("  Escribe números a alternar separados por espacio. [bold]Enter para aceptar[/]: ", end="")

        def render_telegram():
            text = f"🎛️ {question}\n\n"
            for i, (k, desc, _) in enumerate(options, 1):
                box = "✅" if state[k] else "❌"
                text += f"{box} {i}) {k}\n"
            text += "\nEnvía los NÚMEROS a alternar (ej: '2 3') o envía '.' / 'ok' para aceptar."
            return text

        render_terminal()
        self._send(render_telegram())
        
        while True:
            origin, raw = self._wait_for_reply()
            ans = raw.strip()
            
            if not ans or ans.lower() in [".", "ok", "listo", "aceptar", "enter"]:
                if origin == "terminal":
                    self._send("⌨️ Selección confirmada desde la terminal.")
                break
                
            changed = False
            for tok in ans.split():
                if tok.isdigit() and 1 <= int(tok) <= len(keys):
                    k = keys[int(tok) - 1]
                    state[k] = not state[k]
                    changed = True
                    
            if changed:
                render_terminal()
                self._send(render_telegram())
            else:
                msg_err = "No entendí. Envía números para alternar, o Enter para terminar."
                console.print(f"  [yellow]{msg_err}[/]")
                self._send(msg_err)
                
        sel = [k for k in keys if state[k]]
        tracker.update(details="Selección completada, continuando cálculo...")
        return sel

    def problem(self, code: str, title: str, evidence: dict, explanation: str,
                options: Sequence[tuple[str, str]], default: int = 0) -> str:
        text = f"❌ PROBLEMA: {code} - {title}\n\n{explanation}\n\n"
        tracker.update(stage="ERROR", details=f"{code} - {title}")
        for k, v in evidence.items():
            text += f"• {k}: {v}\n"
        self._send(text)
        return self.choose("¿Qué hago?", options, default=default)
        
    def pause(self, msg: str = "Envía cualquier mensaje para continuar..."):
        if self.assume_yes: return
        console.print(f"[bold yellow]PAUSA:[/] {msg} (Presiona Enter o responde en Telegram)")
        self._send(f"⏸️ {msg}")
        tracker.update(details="Pausado por el usuario")
        self._wait_for_reply()
        tracker.update(details="Reanudado")
