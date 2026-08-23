"""Reproduce Fig. S7 for the MAX experiment."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reflectivity import render_reflectivity_figure
if __name__ == "__main__":
    render_reflectivity_figure("MAX", 7)
