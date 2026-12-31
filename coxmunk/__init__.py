__package__ = 'coxmunk'
__version__ = '1.13.0'

from .coxmunk import sunglint
from .wind import whitecap_coverage, glint_whitecap, retrieve_wind_speed, retrieve_wind_speed_map, glint_directions
from .chunks import chunked

__all__ = ['sunglint', 'plot', 'whitecap_coverage', 'glint_whitecap', 'retrieve_wind_speed', 'retrieve_wind_speed_map',
           'glint_directions', 'chunked']


def _cli():
    """Entry point of the ``coxmunk`` command, which needs the plotting dependencies."""
    try:
        from .visu import main
    except ImportError as e:
        raise SystemExit(f'the coxmunk command needs the plotting dependencies ({e.name} is missing): '
                         'pip install "coxmunk[plot]"')
    return main()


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
