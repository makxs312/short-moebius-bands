"""Draws the figures of the paper with Ukrainian labels, for paper_uk.tex and explanation_uk.tex.  python3 -B pictures_uk.py"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
subprocess.run([sys.executable, "-B", str(HERE.parent / "paper" / "draw.py"), "uk", str(HERE)], check=True)
