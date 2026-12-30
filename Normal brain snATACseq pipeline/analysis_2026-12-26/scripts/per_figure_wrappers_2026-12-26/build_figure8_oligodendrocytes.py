"""Figure 8: Oligodendrocyte (NB atlas v1.3).

Thin wrapper. Full layout + v2 scoring logic lives in build_figure_per_ct_nb.py
in the parent directory. Running this file produces:
    Figure 8 <display label> <YYYY-MM-DD>.pdf / .png
in the dated Figures folder.
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from build_figure_per_ct_nb_v13 import build

if __name__ == "__main__":
    build("Oligodendrocyte", "8")
