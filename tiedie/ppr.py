import warnings

import numpy as np
from scipy.sparse import csr_matrix


class PprDiffuser:
    """Personalized PageRank diffusion for directed network analysis."""

    def __init__(self, network, alpha=0.85, tol=1e-8, max_iter=200):
        """Build sparse forward and reverse PageRank transition operators.

        Self-loops are ignored (matching ``ScipyKernel`` and
        ``NetBalancedPermuter``), while isolated nodes appearing only in
        self-loops are retained as dangling nodes.

        Args:
            network: Parsed network dict mapping ``source -> iterable of (interaction, target)``.
            alpha: Damping factor in ``(0, 1)`` (default: ``0.85``).
            tol: True L1 error tolerance ``(alpha / (1 - alpha)) * ||X_new - X||_1 < tol``
                (default: ``1e-8``).
            max_iter: Maximum power-iteration steps (default: ``200``).
        """
        self.alpha = float(alpha)
        if not (0.0 < self.alpha < 1.0):
            raise ValueError(
                f'Damping factor alpha must be in (0, 1), got {self.alpha}'
            )
        self.tol = float(tol)
        self.max_iter = int(max_iter)

        nodes = set()
        fwd_edges = set()
        for source, targets in network.items():
            nodes.add(source)
            for _interaction, target in targets:
                nodes.add(target)
                if source == target:
                    continue
                fwd_edges.add((source, target))

        self.labels = sorted(nodes)
        self.node_order = self.labels
        self.node2index = {node: i for i, node in enumerate(self.labels)}
        self.num_nodes = len(self.labels)

        self._P_fwd = self._build_transition(fwd_edges, reverse=False)
        self._P_rev = self._build_transition(fwd_edges, reverse=True)

    def _build_transition(self, fwd_edges, reverse=False):
        """Build column-stochastic CSR matrix P (zero columns for dangling nodes)."""
        n = self.num_nodes
        if n == 0 or not fwd_edges:
            return csr_matrix((n, n), dtype=np.float64)

        out_deg = np.zeros(n, dtype=np.float64)
        src_idx = np.empty(len(fwd_edges), dtype=np.int32)
        dst_idx = np.empty(len(fwd_edges), dtype=np.int32)

        for k, (u, v) in enumerate(fwd_edges):
            if reverse:
                s = self.node2index[v]
                t = self.node2index[u]
            else:
                s = self.node2index[u]
                t = self.node2index[v]
            src_idx[k] = s
            dst_idx[k] = t
            out_deg[s] += 1.0

        data = 1.0 / out_deg[src_idx]
        # Column-stochastic: entry (dst, src) = 1 / out_deg(src)
        return csr_matrix(
            (data, (dst_idx, src_idx)), shape=(n, n), dtype=np.float64
        )

    def get_labels(self):
        """Return the set of all node labels in this diffuser."""
        return set(self.labels)

    def diffuse_batch(self, vectors, reverse=False):
        """Run batched sparse Personalized PageRank with active-column deflation.

        Exploits the exact linear-system equivalence
        ``(I - alpha * P) y = v, x = y / ||y||_1``, eliminating per-step
        dangling outer products and stopping converged columns early using
        the contraction bound ``(alpha / (1 - alpha)) * ||y_new - y||_1 < tol``.

        Args:
            vectors: 1D ``(N,)`` or 2D ``(N, B)`` array of non-negative
                personalization weights aligned to ``self.node_order``. Columns
                summing to zero fall back to uniform personalization ``1 / N``.
            reverse: If ``True``, diffuse over the reversed directed graph.

        Returns:
            Diffused float64 array of the same shape as ``vectors`` with each
            column normalized to a probability distribution.
        """
        arr = np.asarray(vectors, dtype=np.float64)
        was_1d = arr.ndim == 1
        n = self.num_nodes
        if n == 0:
            return arr.copy()

        V = arr[:, None].copy() if was_1d else arr.copy()
        if V.shape[1] == 0:
            return V[:, 0] if was_1d else V
        if np.any(V < 0.0):
            raise ValueError(
                'Personalization weights for PprDiffuser must be non-negative'
            )

        col_sums = V.sum(axis=0)
        zero_cols = col_sums <= 0.0
        if np.any(zero_cols):
            V[:, zero_cols] = 1.0 / n
            col_sums[zero_cols] = 1.0
        V /= col_sums[None, :]

        P = self._P_rev if reverse else self._P_fwd
        alpha = self.alpha
        # Contraction bound factor: ||y* - y_{t+1}||_1 <= (alpha / (1 - alpha)) * ||y_{t+1} - y_t||_1
        # Since ||y*||_1 >= 1, this also bounds ||x* - x_{t+1}||_1 conservatively.
        err_scale = alpha / (1.0 - alpha)

        Y = V.copy()
        active = np.arange(V.shape[1])

        for _ in range(self.max_iter):
            Y_act = Y[:, active]
            V_act = V[:, active]
            Y_new = alpha * (P @ Y_act) + V_act
            col_err = np.abs(Y_new - Y_act).sum(axis=0) * err_scale
            Y[:, active] = Y_new
            still_active = col_err >= self.tol
            if not np.any(still_active):
                active = active[:0]
                break
            active = active[still_active]

        if active.size > 0:
            warnings.warn(
                f'PprDiffuser did not converge within {self.max_iter} '
                f'iterations for {active.size} vector(s) (alpha={alpha}).',
                RuntimeWarning,
                stacklevel=2,
            )

        Y /= Y.sum(axis=0, keepdims=True)
        return Y[:, 0] if was_1d else Y

    def personal_page_rank(self, p_vector, reverse=False):
        """Compute Personalized PageRank for a single input heat dict."""
        if p_vector:
            arr = np.fromiter(
                (float(p_vector.get(node, 0.0)) for node in self.labels),
                dtype=np.float64,
                count=self.num_nodes,
            )
        else:
            arr = np.zeros(self.num_nodes, dtype=np.float64)

        result = self.diffuse_batch(arr, reverse=reverse)
        return {
            label: float(val)
            for label, val in zip(self.labels, result, strict=True)
        }

    def diffuse(self, p_vector, reverse=False):
        """Diffuse an input heat dict using Personalized PageRank."""
        return self.personal_page_rank(p_vector, reverse=reverse)
