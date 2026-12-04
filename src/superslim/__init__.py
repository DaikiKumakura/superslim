"""SuperSLIM: a compact, NumPy-only predictor of mean transcriptome responses to gene perturbations in learned cell systems."""
from .hub import MODELS, download_model
from .model import Prediction, Ranking, Screen, SuperSLIM

__all__ = ["SuperSLIM", "Prediction", "Screen", "Ranking", "download_model", "MODELS"]
__version__ = "1.0.1"
