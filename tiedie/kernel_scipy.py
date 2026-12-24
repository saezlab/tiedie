from pathlib import Path
from collections.abc import Mapping

import numpy as np
from scipy.sparse import coo_matrix
from scipy.special import ive
from scipy.sparse.linalg import expm


class ScipyKernel:
    """On-the-fly heat diffusion kernel using Chebyshev Laplacian propagation."""

    def __init__(self, network_file, time=0.1):
        """Build a sparse graph Laplacian for heat diffusion.

        Args:
            network_file: Path to a tab-delimited ``.sif`` network file
                (``<source> <interaction> <target>``), or a pre-parsed
                network dict mapping ``source -> iterable of (interaction, target)``.
            time: Diffusion time parameter ``t`` (default: ``0.1``).
        """
        self.time = float(time)
        self._kernel = None

        if isinstance(network_file, Mapping):
            edges, nodes, degrees = self._from_network_dict(network_file)
        else:
            edges, nodes, degrees = self.parse_net(network_file)

        node_order = sorted(nodes)
        num_nodes = len(node_order)
        index2node = dict(enumerate(node_order))
        node2index = {node: idx for idx, node in enumerate(node_order)}

        # Assemble undirected graph Laplacian L = D - A in O(N + E) using float64
        num_entries = num_nodes + len(edges)
        row = np.empty(num_entries, dtype=np.int32)
        col = np.empty(num_entries, dtype=np.int32)
        data = np.empty(num_entries, dtype=np.float64)

        diag_idx = np.arange(num_nodes, dtype=np.int32)
        row[:num_nodes] = diag_idx
        col[:num_nodes] = diag_idx
        deg_arr = np.fromiter(
            (float(degrees.get(node, 0)) for node in node_order),
            dtype=np.float64,
            count=num_nodes,
        )
        data[:num_nodes] = deg_arr

        offset = num_nodes
        lam_max = 0.0
        for u, v in edges:
            ui = node2index[u]
            vi = node2index[v]
            row[offset] = ui
            col[offset] = vi
            data[offset] = -1.0
            offset += 1
            # Anderson-Morley (1985) provable upper bound: lambda_max(L) <= max_{u~v}(d_u + d_v)
            pair_deg = deg_arr[ui] + deg_arr[vi]
            if pair_deg > lam_max:
                lam_max = pair_deg

        L_coo = coo_matrix(
            (data, (row, col)),
            shape=(num_nodes, num_nodes),
            dtype=np.float64,
        )
        self.laplacian = L_coo.tocsc()
        self._laplacian_csr = L_coo.tocsr()
        self._lam_max = float(lam_max)
        self.index2node = index2node
        self.node2index = node2index
        self.labels = node_order
        self.node_order = node_order
        self.nrows = num_nodes
        self.ncols = num_nodes

    @property
    def kernel(self):
        """Lazily materialize the full matrix exponential ``expm(-t * L)``."""
        if self._kernel is None:
            self._kernel = expm(-self.time * self.laplacian)
        return self._kernel

    @kernel.setter
    def kernel(self, value):
        self._kernel = value

    def get_labels(self):
        """Return the set of all node/gene labels used by this kernel object."""
        return set(self.labels)

    def print_laplacian(self):
        """Print non-zero Laplacian entries for debugging."""
        cx = self.laplacian.tocoo()
        for i, j, v in zip(cx.row, cx.col, cx.data, strict=True):
            a = self.index2node[i]
            b = self.index2node[j]
            print('\t'.join([a, b, str(v)]))

    @staticmethod
    def _from_network_dict(network):
        """Build undirected simple-graph edges, nodes, and degrees from a parsed dict."""
        edges = set()
        nodes = set()
        degrees = {}
        for source, targets in network.items():
            nodes.add(source)
            for _interaction, target in targets:
                nodes.add(target)
                if source == target:
                    continue
                if (source, target) in edges:
                    continue
                edges.add((source, target))
                edges.add((target, source))
                degrees[source] = degrees.get(source, 0) + 1
                degrees[target] = degrees.get(target, 0) + 1
        return edges, nodes, degrees

    def parse_net(self, network):
        """Parse a ``.sif`` network into undirected edges, nodes, and degrees.

        Self-loops and duplicate edges are ignored for Laplacian construction,
        while nodes appearing only in self-loops are still retained in ``nodes``
        with degree 0.
        """
        edges = set()
        nodes = set()
        degrees = {}
        with open(Path(network)) as fh:
            for line in fh:
                stripped = line.strip()
                if not stripped:
                    continue
                parts = stripped.split('\t')
                if len(parts) < 3:
                    continue
                source = parts[0]
                target = parts[2]
                nodes.add(source)
                nodes.add(target)

                if source == target or (source, target) in edges:
                    continue

                edges.add((source, target))
                edges.add((target, source))
                degrees[source] = degrees.get(source, 0) + 1
                degrees[target] = degrees.get(target, 0) + 1

        return (edges, nodes, degrees)

    def _chebyshev_coeffs(self, tol=1e-14):
        """Compute exact scaled Chebyshev coefficients for ``exp(-t * L)``."""
        z = 0.5 * self.time * self._lam_max
        K = 1
        while 2.0 * float(ive(K, z)) > tol:
            K = int(K * 1.5) + 4
        ks = np.arange(K + 1)
        coeffs = np.asarray(ive(ks, z), dtype=np.float64)
        coeffs[1:] *= 2.0 * ((-1.0) ** ks[1:])
        nonzero = np.flatnonzero(np.abs(coeffs) > tol * 0.1)
        last = int(nonzero[-1]) if nonzero.size else 0
        return coeffs[: last + 1]

    def diffuse_batch(self, vectors, reverse=False, chunk_size=64):
        """Diffuse one or more heat vectors aligned to ``self.node_order``.

        Uses a cache-tiled Chebyshev polynomial expansion with scaled modified
        Bessel coefficients (``scipy.special.ive``) over the provable spectral
        interval ``[0, lam_max]``, converging to machine precision in
        ``O(sqrt(t * lam_max))`` sparse matrix-vector products.

        Args:
            vectors: 1D ``(N,)`` or 2D ``(N, B)`` array of input heats.
            reverse: Unused for symmetric undirected Laplacian; kept for API
                consistency with directed diffusers.
            chunk_size: Number of columns propagated per cache-tiled block.

        Returns:
            Diffused float64 array of the same shape as ``vectors``.
        """
        V = np.asarray(vectors, dtype=np.float64)
        if (
            V.size == 0
            or self.nrows == 0
            or self._lam_max <= 0.0
            or self.time == 0.0
        ):
            return V.copy()

        if self._kernel is not None:
            K = self._kernel.T if reverse else self._kernel
            return np.asarray(K @ V, dtype=np.float64)

        was_1d = V.ndim == 1
        V2 = V[:, None] if was_1d else V
        coeffs = self._chebyshev_coeffs()
        order = len(coeffs) - 1
        inv_a = 2.0 / self._lam_max
        L_csr = self._laplacian_csr

        n, b = V2.shape
        out = np.empty((n, b), dtype=np.float64)
        step = max(1, int(chunk_size))

        for start in range(0, b, step):
            end = min(start + step, b)
            T0 = np.ascontiguousarray(V2[:, start:end], dtype=np.float64)
            res = coeffs[0] * T0
            if order >= 1:
                T1 = inv_a * (L_csr @ T0) - T0
                res += coeffs[1] * T1
                for k in range(2, order + 1):
                    T2 = (2.0 * inv_a) * (L_csr @ T1) - 2.0 * T1 - T0
                    res += coeffs[k] * T2
                    T0, T1 = T1, T2
            out[:, start:end] = res

        return out[:, 0] if was_1d else out

    def kernel_multiply_one(self, vector, reverse=False):
        """Multiply the diffusion operator by the supplied input heat dict."""
        arr = np.fromiter(
            (float(vector.get(label, 0.0)) for label in self.labels),
            dtype=np.float64,
            count=self.nrows,
        )
        diffused = self.diffuse_batch(arr, reverse=reverse)
        return {
            label: float(val)
            for label, val in zip(self.labels, diffused, strict=True)
        }

    def diffuse(self, vector, reverse=False):
        """Diffuse input heats over the graph Laplacian."""
        return self.kernel_multiply_one(vector, reverse=reverse)
