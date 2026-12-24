import numpy as np


class ProbDistance:
    """Distance metrics between probability / heat vectors."""

    @staticmethod
    def get_symmetric_measure(v1, v2, measure='kl_div', symmetric=True):
        """Compute a (symmetric or asymmetric) distance between two heat dicts.

        Args:
            v1: First dict mapping labels to non-negative numeric values.
            v2: Second dict mapping labels to non-negative numeric values.
            measure: Distance metric name (currently only ``'kl_div'``).
            symmetric: If ``True``, return the Jensen-style symmetrized KL
                ``(KL(v1 || v2) + KL(v2 || v1)) / 2``.

        Returns:
            Non-negative floating-point distance.
        """
        if measure == 'kl_div' and symmetric:
            return ProbDistance.get_sym_kl_div(v1, v2)
        if measure == 'kl_div' and not symmetric:
            return ProbDistance.get_kl_div(v1, v2)
        raise NotImplementedError(f'Method {measure!r} is not implemented')

    @staticmethod
    def get_sym_kl_div(v1, v2):
        """Return the symmetric Kullback-Leibler divergence ``(KL(v1||v2) + KL(v2||v1)) / 2``."""
        return 0.5 * (
            ProbDistance.get_kl_div(v1, v2) + ProbDistance.get_kl_div(v2, v1)
        )

    @staticmethod
    def get_kl_div(v1, v2, epsilon=1e-5):
        """Compute scale-invariant Kullback-Leibler divergence ``KL(v1 || v2)`` in O(N).

        Normalizes each vector to a probability distribution first (so results
        are invariant to heat scaling such as PageRank vs. TieDIE heat scale),
        then applies Laplace smoothing ``epsilon`` before computing
        ``sum(p * log(p / q))``.

        Args:
            v1: First heat/probability dict.
            v2: Second heat/probability dict.
            epsilon: Positive smoothing pseudo-count (default: ``1e-5``).

        Returns:
            Non-negative float KL divergence in nats.
        """
        keys = list(set(v1) | set(v2))
        if not keys:
            return 0.0

        eps = float(epsilon)
        a1 = np.fromiter(
            (float(v1.get(k, 0.0)) for k in keys),
            dtype=np.float64,
            count=len(keys),
        )
        a2 = np.fromiter(
            (float(v2.get(k, 0.0)) for k in keys),
            dtype=np.float64,
            count=len(keys),
        )

        s1 = float(a1.sum())
        s2 = float(a2.sum())
        p = (a1 / s1) if s1 > 0.0 else np.zeros_like(a1)
        q = (a2 / s2) if s2 > 0.0 else np.zeros_like(a2)

        p = p + eps
        p /= p.sum()
        q = q + eps
        q /= q.sum()

        div = float(np.sum(p * np.log(p / q)))
        return max(0.0, div)
