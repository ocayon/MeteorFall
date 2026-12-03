"""Sources of uniform random numbers for the stochastic fragmentation model.

The fragmentation routine draws scalars one at a time, like MATLAB
``rand()`` in the thesis code. :class:`SequenceRandomSource` replays a fixed
sequence, which is how the port is compared draw-for-draw with MATLAB.
"""

from typing import Protocol, Sequence

import numpy as np


class RandomSource(Protocol):
    """Anything that returns uniform numbers in [0, 1) one at a time."""

    def uniform(self) -> float:
        """Return the next uniform random number in [0, 1)."""
        ...


class NumpyRandomSource:
    """Uniform numbers from a seeded NumPy generator."""

    def __init__(self, seed: int | np.random.SeedSequence | None = None) -> None:
        self._generator = np.random.default_rng(seed)
        self.n_drawn = 0

    def uniform(self) -> float:
        """Return the next uniform random number in [0, 1)."""
        self.n_drawn += 1
        return float(self._generator.random())


class SequenceRandomSource:
    """Replays a fixed sequence of uniform numbers.

    Raises:
        IndexError: When more numbers are drawn than the sequence holds.
    """

    def __init__(self, values: Sequence[float]) -> None:
        self._values = [float(v) for v in values]
        self.n_drawn = 0

    def uniform(self) -> float:
        """Return the next number of the sequence."""
        value = self._values[self.n_drawn]
        self.n_drawn += 1
        return value
