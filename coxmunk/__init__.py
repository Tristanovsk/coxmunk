__package__ = 'coxmunk'
__version__ = '1.3.1'

from .coxmunk import sunglint
from .wind import whitecap_coverage, glint_whitecap, retrieve_wind_speed, glint_directions

__all__ = ['sunglint', 'plot', 'whitecap_coverage', 'glint_whitecap', 'retrieve_wind_speed', 'glint_directions']


def __getattr__(name):
    # plotting is imported on first use, so that the computations only need numpy and scipy
    if name == 'plot':
        try:
            from .visu import plot
        except ImportError as e:
            raise ImportError(f'coxmunk.plot needs the plotting dependencies ({e.name} is missing): '
                              'pip install "coxmunk[plot]"') from e
        return plot
    raise AttributeError(f'module {__name__!r} has no attribute {name!r}')
