"""ca_epidemia: autômatos celulares para epidemias SIR/SEIR e análise fractal."""
from .automato import AutomatoEpidemico, ParametrosAC, S, E, I, R
from . import edo, fractal

__all__ = ["AutomatoEpidemico", "ParametrosAC", "S", "E", "I", "R", "edo", "fractal"]
