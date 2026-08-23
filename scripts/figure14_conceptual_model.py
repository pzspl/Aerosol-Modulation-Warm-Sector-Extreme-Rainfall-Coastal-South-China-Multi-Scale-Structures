"""Stage the author-approved conceptual artwork as manuscript Fig. 14.

The conceptual model is an authored diagram, not a numerical diagnostic. Set
``AEROSOL_MCS_FIGURE14_ARTWORK`` to its final source bitmap.
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.image as mpimg
import matplotlib.pyplot as plt

from common import save_figure
from config import FIGURE14_ARTWORK


if __name__ == "__main__":
    image = mpimg.imread(FIGURE14_ARTWORK)
    figure, axis = plt.subplots(figsize=(7.0, 8.4))
    axis.imshow(image)
    axis.axis("off")
    save_figure(figure, "figure14_conceptual_model", dpi=600)
