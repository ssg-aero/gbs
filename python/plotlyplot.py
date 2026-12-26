"""Former name of pygbs.render.plotly, kept until v1.0: the same module object, so that a name
replaced here is replaced there too."""
import sys

from pygbs.render import plotly as _module

sys.modules[__name__] = _module
