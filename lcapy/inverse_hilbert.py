"""This module provides support for inverse Hilbert transforms.

Copyright 2024 Michael Hayes, UCECE
"""

from .hilbert import HilbertTransformer


class InverseHilbertTransformer(HilbertTransformer):

    # The inverse Hilbert transform is the negated Hilbert transform,
    # see HilbertTransformer.term().

    name = 'inverse Hilbert transform'
    is_inverse = True


inverse_hilbert_transformer = InverseHilbertTransformer()


def IHT(expr, t, **kwargs):
    """Compute inverse Hilbert transform of expr.

    Note, if the original function has a constant then
    it cannot be recovered."""

    return inverse_hilbert_transformer.transform(expr, t, **kwargs)


def inverse_hilbert_transform(expr, t, **kwargs):
    """Compute inverse Hilbert transform of expr.

    Note, if the original function has a constant then
    it cannot be recovered."""

    return inverse_hilbert_transformer.transform(expr, t, **kwargs)
