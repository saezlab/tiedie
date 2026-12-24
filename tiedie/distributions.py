import math

from scipy.stats import norm


class Dist:
    """Parameterized background distributions for empirical TieDIE scoring."""

    def __init__(self, training_data, method='gaussian'):
        self.fit = {}
        self.mean = 0.0
        self.sd = 0.0
        if method == 'gaussian':
            self.fit_norm(training_data)

    @staticmethod
    def fit_log_norm(vector, test_value, tail='upper', epsilon=1e-5):
        """Fit a log-normal distribution and compute the tail p-value.

        Args:
            vector: Background sample values.
            test_value: Observed test value.
            tail: Which tail to evaluate: ``'upper'`` (default, appropriate
                for upper-tail scores such as ``alpha_score``), ``'lower'``,
                or ``'two-sided'``.
            epsilon: Small positive shift applied before taking ``log``.

        Returns:
            Tail p-value in ``[0, 1]``.
        """
        eps = float(epsilon)
        log_vals = [math.log(float(v) + eps) for v in vector]
        mean, sd = norm.fit(log_vals)
        log_test = math.log(float(test_value) + eps)

        if sd == 0.0:
            if tail == 'upper':
                return 0.0 if log_test > mean else 1.0
            if tail == 'lower':
                return 0.0 if log_test < mean else 1.0
            if tail == 'two-sided':
                return 1.0 if log_test == mean else 0.0
            raise ValueError(f'Unknown tail option: {tail!r}')

        if tail == 'upper':
            return float(norm.sf(log_test, loc=mean, scale=sd))
        if tail == 'lower':
            return float(norm.cdf(log_test, loc=mean, scale=sd))
        if tail == 'two-sided':
            return float(2.0 * norm.sf(abs(log_test - mean) / sd))
        raise ValueError(f'Unknown tail option: {tail!r}')

    def fit_norm(self, vector):
        """Fit a Gaussian distribution to ``vector``."""
        mean, sd = norm.fit(list(vector))
        self.mean = float(mean)
        self.sd = float(sd)

    def get_p(self, test_value):
        """Get exact two-tailed normal p-value for ``test_value``."""
        val = float(test_value)
        if self.sd == 0.0:
            return 1.0 if val == self.mean else 0.0
        return float(2.0 * norm.sf(abs(val - self.mean) / self.sd))

    def get_z(self, test_value):
        """Get z-score for ``test_value`` against the fitted distribution."""
        val = float(test_value)
        if self.sd == 0.0:
            if val == self.mean:
                return 0.0
            return math.copysign(float('inf'), val - self.mean)
        return float((val - self.mean) / self.sd)
