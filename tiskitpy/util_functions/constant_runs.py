"""
Find runs of identical values
"""
import numpy as np


def constant_runs(data, min_samples=100):
    """
    Return the runs of at least min_samples consecutive identical values

    Values must be exactly equal.  Masked samples are never part of a run and
    a run does not continue across them.

    Args:
        data (:class:`numpy.ndarray`): 1-D data, can be masked
        min_samples (int): shortest run to return (at least 2)
    Returns:
        (list of tuple): (first index, last index + 1) of each run
    """
    if min_samples < 2:
        raise ValueError(f'{min_samples=} is less than 2')
    if len(data) < min_samples:
        return []
    mask = np.ma.getmaskarray(data)
    values = np.ma.getdata(data)
    changes = (values[1:] != values[:-1]) | (mask[1:] != mask[:-1])
    edges = np.concatenate(([0], np.flatnonzero(changes) + 1, [len(values)]))
    starts, ends = edges[:-1], edges[1:]
    keep = (ends - starts >= min_samples) & ~mask[starts]
    return [(int(i), int(j)) for i, j in zip(starts[keep], ends[keep])]
