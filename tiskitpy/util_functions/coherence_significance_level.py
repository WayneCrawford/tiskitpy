"""
coherence significance level
"""


def coherence_significance_level(n_windows, prob=0.95):
    """
    Magnitude-squared coherence that incoherent data exceed with
    probability 1-prob

    Compare to ``|Gxy|^2/(Gxx*Gyy)``, which is what
    :meth:`SpectralDensity.coherence` returns, NOT to its square root.

    Definition: 1 - (1-prob)**(1/(n_windows-1))

    For n_windows >> 1, the 95% significance level is ~ 3/n_windows

    Reference: Thompson (1979), Coherence significance levels, J. Atmos. Sci.,
    36, 2020-2021

    Args:
        n_windows (float): number of independent windows.  With only one, the
            coherence is always 1 and so is the significance level
        prob (float): significance level (between 0 and 1)
    Returns:
        (float): significance level, between 0 and 1
    """
    assert prob >= 0 and prob <= 1
    if n_windows < 1:
        raise ValueError(f"Can't have less than one window: {n_windows=}")
    if n_windows == 1:
        return 1.
    return 1 - (1 - prob) ** (1 / (n_windows - 1))
