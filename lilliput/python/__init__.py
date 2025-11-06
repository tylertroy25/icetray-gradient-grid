from icecube import icetray, gulliver
from icecube.load_pybindings import load_pybindings
from .i3minuit import IMinuitMinimizer

load_pybindings(__name__, __path__)

icetray.load("lilliput", False)
icetray.load("gulliver-modules", False)
