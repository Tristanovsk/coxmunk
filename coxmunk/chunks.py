# coding=utf-8
r'''
Computations over large maps in pieces, to bound the memory.

The functions of the package are vectorized: :class:`coxmunk.coxmunk.sunglint` and
:func:`coxmunk.uncertainty.glint_uncertainty` take whole maps of angles and wind speeds. Their
intermediate arrays take about 300 bytes per pixel at peak, i.e. 3 GB for a 10980 x 10980 Sentinel-2 tile
at 10 m. :func:`chunked` runs such a function on pieces of the maps and puts the results back together: the
peak memory is then that of one piece (about 80 MB with the default :data:`CHUNK_SIZE`) plus the outputs,
and the results are those of a single call (exactly: the computations are pixel by pixel).

>>> import numpy as np
>>> from coxmunk import sunglint
>>> from coxmunk.chunks import chunked
>>> sza, vza, azi = np.full((1000, 1000), 30.), np.full((1000, 1000), 20.), np.full((1000, 1000), 160.)
>>> I, Q, U, V = chunked(lambda s, v, a: sunglint(s, v, a).sunglint(7.), sza, vza, azi)
>>> I.shape
(1000, 1000)
'''
import numpy as np

#: default number of pixels of a piece (2**18: about 80 MB at the peak of sunglint or glint_uncertainty)
CHUNK_SIZE = 2 ** 18


def _piece(a, i0, i1):
    '''Pixels i0 to i1 of the flattened (broadcast) map ``a``, without copying the whole map.'''
    if a.flags.c_contiguous:
        return a.reshape(-1)[i0:i1]
    return a.flat[i0:i1]   # broadcast or strided view: copy of the piece only


def chunked(func, *maps, size=CHUNK_SIZE, **kwargs):
    r'''
    ``func(*maps, **kwargs)`` computed on pieces of ``size`` pixels of the maps, to bound the memory.

    The positional arguments ``maps`` are broadcast together; each call of ``func`` gets the same pixels of all
    of them, as 1-D arrays. The keyword arguments are passed unchanged to all the calls; wrap ``func`` in a
    ``lambda`` to give it other maps as keywords (e.g. a wind map). ``func`` must compute pixel by pixel
    (as the functions of the package do), so that the result does not depend on the cut.

    Parameters
    ----------
    func : callable
        Function of the maps: returns an array (or number), or a tuple, list or named tuple of them. Each
        returned array has the length of the piece as first dimension, possibly followed by other ones (e.g.
        ``(n, 3)`` of :func:`coxmunk.wind.glint_whitecap`), or is a number (broadcast to the piece).
    *maps : array_like
        Maps of the pixels (angles, wind speeds...), broadcast together.
    size : int, optional
        Number of pixels of a piece (default :data:`CHUNK_SIZE`).
    **kwargs
        Other arguments of ``func``, the same for all the pieces.

    Returns
    -------
    numpy.ndarray or tuple or list
        The outputs of ``func``, of the broadcast shape of the maps (followed by their other dimensions), in a
        container of the same type as those of ``func``. With maps that are all numbers, ``func`` is called
        once and its result returned as is.

    Examples
    --------
    >>> import numpy as np
    >>> from coxmunk import sunglint
    >>> from coxmunk.chunks import chunked
    >>> from coxmunk.uncertainty import glint_uncertainty
    >>> rng = np.random.default_rng(0)
    >>> sza, vza, azi = rng.uniform(20, 60, (300, 400)), rng.uniform(0, 12, (300, 400)), rng.uniform(0, 360, 400)
    >>> unc, low, high = chunked(glint_uncertainty, sza, vza, azi, 7., size=50_000)
    >>> ws = rng.uniform(2, 12, (300, 400))
    >>> I = chunked(lambda s, v, a, w: sunglint(s, v, a).intensity(w, stats='cm_iso'), sza, vza, azi, ws)
    >>> I.shape
    (300, 400)
    '''
    size = int(size)
    if size < 1:
        raise ValueError(f'size must be at least 1, not {size}')
    maps = [np.asarray(a) for a in maps]
    shape = np.broadcast_shapes(*(a.shape for a in maps))
    if not shape:
        return func(*maps, **kwargs)
    maps = [np.broadcast_to(a, shape) for a in maps]
    n = int(np.prod(shape))

    outputs, container = None, None
    for i0 in range(0, n, size):
        i1 = min(i0 + size, n)
        res = func(*(_piece(a, i0, i1) for a in maps), **kwargs)
        items = list(res) if isinstance(res, (tuple, list)) else [res]
        if outputs is None:
            container = type(res) if isinstance(res, (tuple, list)) else None
            outputs = []
            for x in items:
                x = np.asarray(x)
                if x.ndim == 0:
                    trailing = ()
                elif x.shape[0] == i1 - i0:
                    trailing = x.shape[1:]
                else:
                    raise ValueError(f'func returned an array of shape {x.shape} for a piece of {i1 - i0} pixels')
                outputs.append(np.empty((n,) + trailing, dtype=x.dtype))
        if len(items) != len(outputs):
            raise ValueError('func returned a different number of outputs for two pieces')
        for out, x in zip(outputs, items):
            out[i0:i1] = x   # a number is broadcast to the piece
    outputs = [out.reshape(shape + out.shape[1:]) for out in outputs]
    if container is None:
        return outputs[0]
    if hasattr(container, '_fields'):   # named tuple
        return container(*outputs)
    return container(outputs)
