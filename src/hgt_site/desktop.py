"""Small native controller for the downloadable HGT-Site desktop app."""

from __future__ import annotations

import queue
import threading
import tkinter as tk
import webbrowser
from tkinter import ttk

from .gui import launch


def main() -> None:
    """Start the local interface and show a small window with Open and Quit."""
    root = tk.Tk()
    root.title("HGT-Site")
    root.resizable(False, False)
    root.geometry("360x150")

    status = tk.StringVar(value="Starting the local interface…")
    ttk.Label(root, textvariable=status, wraplength=320).pack(padx=18, pady=(20, 12))
    startup_events: queue.Queue[tuple[bool, str]] = queue.Queue()
    url: list[str] = []
    stop_event = threading.Event()
    open_button = ttk.Button(root, text="Open HGT-Site", state="disabled")
    open_button.pack(pady=4)
    quit_button = ttk.Button(root, text="Stop and quit", command=lambda: _stop(root, stop_event))
    quit_button.pack(pady=4)

    def open_interface() -> None:
        try:
            webbrowser.open(url[0])
        except (IndexError, webbrowser.Error):
            status.set("Could not open the browser. Restart the app and try again.")

    open_button.configure(command=open_interface)

    def server_ready(local_url: str) -> None:
        startup_events.put((True, local_url))

    def run_server() -> None:
        try:
            launch(no_browser=True, on_ready=server_ready, stop_event=stop_event)
        except Exception as error:
            startup_events.put((False, str(error)))

    def check_startup() -> None:
        try:
            started, value = startup_events.get_nowait()
        except queue.Empty:
            if root.winfo_exists():
                root.after(100, check_startup)
            return
        if started:
            url.append(value)
            _ready(status, open_button)
        else:
            status.set(f"Could not start HGT-Site: {value}")

    threading.Thread(target=run_server, name="hgt-site-server", daemon=True).start()
    root.after(100, check_startup)
    root.protocol("WM_DELETE_WINDOW", lambda: _stop(root, stop_event))
    root.mainloop()


def _ready(status: tk.StringVar, button: ttk.Button) -> None:
    status.set("Running on this computer only. Close this window to stop and clean up.")
    button.configure(state="normal")


def _stop(root: tk.Tk, event: threading.Event) -> None:
    event.set()
    root.destroy()


if __name__ == "__main__":
    main()
