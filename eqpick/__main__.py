"""eqpick [data folder]"""
import os
import sys

from .app import App

if len(sys.argv) > 1 and not os.path.isdir(sys.argv[1]):
    sys.exit(f"Not a folder: {sys.argv[1]}")
App(os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None).mainloop()
