import numpy as np
from scipy.sparse import csr_matrix


class Kernel:
    """Pre-computed heat diffusion kernel for network analysis."""

    def __init__(self, kernel_files):
        """Load one or more colon-separated tab-delimited kernel matrices.

        Args:
            kernel_files: Path (or colon-separated paths) to tab-delimited
                matrix files with a column header row and first-column row labels.
        """
        self.kernels = {}
        self.labels = {}
        self.row_labels = {}
        self.ncols = {}
        self.nrows = {}

        for kernel_path in kernel_files.split(':'):
            col_labels, row_labels, matrix = self._load_kernel_file(kernel_path)
            self.kernels[kernel_path] = matrix
            self.labels[kernel_path] = col_labels
            self.row_labels[kernel_path] = row_labels
            self.nrows[kernel_path] = matrix.shape[0]
            self.ncols[kernel_path] = matrix.shape[1]

        all_labels = set()
        for label_list in self.labels.values():
            all_labels.update(label_list)
        for label_list in self.row_labels.values():
            all_labels.update(label_list)

        self.node_order = sorted(all_labels)
        self.node2index = {
            node: idx for idx, node in enumerate(self.node_order)
        }

    @staticmethod
    def _load_kernel_file(kernel_path):
        """Fast tab-delimited kernel matrix parser with header validation."""
        with open(kernel_path) as fh:
            header = fh.readline()
            if not header:
                raise ValueError(f'Empty kernel file: {kernel_path}')
            col_labels = header.rstrip('\r\n').split('\t')[1:]
            ncols = len(col_labels)

            row_labels = []
            rows = []
            for line in fh:
                stripped = line.rstrip('\r\n')
                if not stripped:
                    continue
                first_tab = stripped.find('\t')
                if first_tab == -1:
                    raise ValueError(
                        f'Malformed row in kernel file {kernel_path}: {stripped!r}'
                    )
                row_labels.append(stripped[:first_tab])
                row_vals = np.fromstring(
                    stripped[first_tab + 1 :], dtype=np.float64, sep='\t'
                )
                if row_vals.size != ncols:
                    raise ValueError(
                        f'Column count mismatch in {kernel_path}: expected '
                        f'{ncols}, got {row_vals.size}'
                    )
                rows.append(row_vals)

        matrix = (
            np.vstack(rows) if rows else np.empty((0, ncols), dtype=np.float64)
        )

        # If row labels are a permutation of col_labels, reorder rows to match col_labels
        if row_labels != col_labels and set(row_labels) == set(col_labels):
            row_idx = {label: i for i, label in enumerate(row_labels)}
            perm = [row_idx[label] for label in col_labels]
            matrix = matrix[perm, :]
            row_labels = list(col_labels)

        return col_labels, row_labels, np.ascontiguousarray(matrix)

    def get_labels(self):
        """Return the set of all node/gene labels used by this kernel object."""
        return set(self.node_order)

    def diffuse_batch(self, vectors, reverse=False):
        """Diffuse one or more heat vectors aligned to ``self.node_order``.

        Automatically exploits seed sparsity via sparse-dense SpMM when
        input density is below 25%, reducing cost from ``O(N^2 * B)`` to
        ``O(N * nnz(V))``.

        Args:
            vectors: 1D ``(N,)`` or 2D ``(N, B)`` array of input heats.
            reverse: If ``True``, multiply by ``K.T`` instead of ``K``.

        Returns:
            Diffused float64 array of the same shape as ``vectors``.
        """
        V = np.asarray(vectors, dtype=np.float64)
        if V.size == 0 or len(self.node_order) == 0:
            return V.copy()

        was_1d = V.ndim == 1
        out = np.zeros_like(V, dtype=np.float64)
        use_sparse = (not was_1d) and (np.count_nonzero(V) * 4 < V.size)

        for kernel_path, mat in self.kernels.items():
            col_labels = self.labels[kernel_path]
            row_labels = self.row_labels[kernel_path]
            col_idx = np.fromiter(
                (self.node2index[label] for label in col_labels),
                dtype=np.intp,
                count=len(col_labels),
            )
            row_idx = np.fromiter(
                (self.node2index[label] for label in row_labels),
                dtype=np.intp,
                count=len(row_labels),
            )
            if reverse:
                # K.T maps row_labels -> col_labels
                sub_V = V[row_idx]
                if use_sparse:
                    prod = (csr_matrix(sub_V.T) @ mat).T
                else:
                    prod = mat.T @ sub_V
                out[col_idx] += prod
            else:
                # K maps col_labels -> row_labels
                sub_V = V[col_idx]
                if use_sparse:
                    prod = (csr_matrix(sub_V.T) @ mat.T).T
                else:
                    prod = mat @ sub_V
                out[row_idx] += prod

        return out

    def kernel_multiply_one(self, kernel, vector, reverse=False):
        """Multiply a single constituent kernel by the supplied input heat dict."""
        mat = self.kernels[kernel]
        if reverse:
            in_labels = self.row_labels[kernel]
            out_labels = self.labels[kernel]
            op = mat.T
        else:
            in_labels = self.labels[kernel]
            out_labels = self.row_labels[kernel]
            op = mat

        arr = np.fromiter(
            (float(vector.get(label, 0.0)) for label in in_labels),
            dtype=np.float64,
            count=len(in_labels),
        )
        value = op @ arr

        return {
            label: float(val)
            for label, val in zip(out_labels, value, strict=True)
        }

    def add_vectors(self, vector_list):
        """Sum a list of dict heat vectors element-wise."""
        total = {}
        for vec in vector_list:
            for key, val in vec.items():
                total[key] = total.get(key, 0.0) + val
        return total

    def diffuse(self, vector, reverse=False):
        """Diffuse input heats over all constituent kernels and sum results."""
        return_vectors = [
            self.kernel_multiply_one(kernel, vector, reverse=reverse)
            for kernel in self.kernels
        ]
        return self.add_vectors(return_vectors)
