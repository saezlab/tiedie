import numpy as np


class NetBalancedPermuter:
    """Degree-stratified permutation generator for an input heat set.

    Network nodes are sorted by degree (undirected simple degree for heat
    kernels, or directed out-degree for Personalized PageRank) and greedily
    partitioned into contiguous degree-matched blocks so that every block
    contains at least ``block_multiple`` swap candidates per seed inside that
    block and 100% of network nodes belong to a block.
    """

    def __init__(
        self,
        network,
        up_set,
        seed=None,
        block_multiple=10,
        degree_mode='undirected',
    ):
        """Initialize degree-stratified blocks for permuting ``up_set``.

        Args:
            network: Parsed network dict ``{source: iterable of (interaction, target)}``.
            up_set: Dict mapping input node names to numeric heats.
            seed: Optional RNG seed (or ``np.random.Generator``) for reproducibility.
            block_multiple: Minimum ratio of block size to the number of seeds
                placed inside that block (default: ``10``).
            degree_mode: ``'undirected'`` (default, simple undirected degree
                matching ``ScipyKernel``) or ``'out'`` (directed out-degree
                with in-degree tie-breaking, matching forward ``PprDiffuser``).
        """
        if degree_mode not in ('undirected', 'out'):
            raise ValueError(
                f"degree_mode must be 'undirected' or 'out', got {degree_mode!r}"
            )
        self.degree_mode = degree_mode

        self.degrees = {}
        in_degrees = {}
        seen_edges = set()
        for source, targets in network.items():
            self.degrees.setdefault(source, 0)
            in_degrees.setdefault(source, 0)
            for _interaction, target in targets:
                self.degrees.setdefault(target, 0)
                in_degrees.setdefault(target, 0)
                if source == target:
                    continue
                if degree_mode == 'out':
                    edge = (source, target)
                    if edge in seen_edges:
                        continue
                    seen_edges.add(edge)
                    self.degrees[source] += 1
                    in_degrees[target] += 1
                else:
                    edge = (
                        (source, target)
                        if source < target
                        else (target, source)
                    )
                    if edge in seen_edges:
                        continue
                    seen_edges.add(edge)
                    self.degrees[source] += 1
                    self.degrees[target] += 1

        if degree_mode == 'out':
            sorted_items = sorted(
                self.degrees.items(),
                key=lambda x: (-x[1], -in_degrees[x[0]], x[0]),
            )
        else:
            sorted_items = sorted(
                self.degrees.items(), key=lambda x: (-x[1], x[0])
            )

        self.sorted_degrees = sorted_items
        num_nodes = len(sorted_items)

        # Retain only input nodes present in the network
        self._input_scores = {
            node: float(score)
            for node, score in up_set.items()
            if node in self.degrees
        }
        self.nodes = list(self._input_scores.keys())
        mult = max(2, int(block_multiple))

        # Partition ALL nodes into contiguous degree-grouped blocks: nodes with
        # identical degree always stay together (avoiding alphabetical name-prefix
        # clustering of paralog families), and adjacent degree tiers merge
        # until each block has >= max(eff_mult, 2 * cur_seeds) swap candidates.
        self.blocks = self._build_blocks(sorted_items, self._input_scores, mult)
        self.block_size = (
            max((len(b) for b in self.blocks), default=0) if num_nodes else 0
        )

        # Precompute only active blocks that contain >= 1 input seed node
        self._active_blocks = []
        for block in self.blocks:
            block_heats = [
                self._input_scores[node]
                for node in block
                if node in self._input_scores
            ]
            if block_heats:
                self._active_blocks.append(
                    (block, np.asarray(block_heats, dtype=np.float64))
                )

        self.rng = np.random.default_rng(seed)

    @staticmethod
    def _build_blocks(sorted_items, input_scores, block_multiple):
        """Partition degree-sorted ``(node, degree)`` items into degree-grouped blocks.

        Keeps all nodes of identical degree in the same block (preventing
        alphabetical sub-binning of gene families/paralogs) and merges adjacent
        degree tiers until each block has sufficient swap diversity.
        """
        num_nodes = len(sorted_items)
        if num_nodes == 0:
            return []

        total_seeds = len(input_scores)
        if total_seeds == 0:
            return [[node for node, _deg in sorted_items]]

        eff_mult = min(block_multiple, max(2, num_nodes // total_seeds))
        if num_nodes < 2 * eff_mult:
            return [[node for node, _deg in sorted_items]]

        # Group consecutive nodes with identical degree
        deg_groups = []
        for node, deg in sorted_items:
            if not deg_groups or deg_groups[-1][0] != deg:
                deg_groups.append((deg, [node]))
            else:
                deg_groups[-1][1].append(node)

        rem_nodes = num_nodes
        rem_seeds = total_seeds
        blocks = []
        cur_block = []
        cur_seeds = 0

        for _deg, group_nodes in deg_groups:
            group_seeds = sum(1 for n in group_nodes if n in input_scores)
            cur_block.extend(group_nodes)
            cur_seeds += group_seeds
            rem_nodes -= len(group_nodes)
            rem_seeds -= group_seeds

            min_needed_here = max(eff_mult, 2 * cur_seeds)
            min_needed_rest = max(eff_mult, 2 * rem_seeds)

            if (
                len(cur_block) >= min_needed_here
                and rem_nodes >= min_needed_rest
            ):
                blocks.append(cur_block)
                cur_block = []
                cur_seeds = 0

        if cur_block:
            if (
                blocks
                and cur_seeds > 0
                and len(cur_block) < max(2, 2 * cur_seeds)
            ):
                blocks[-1].extend(cur_block)
            else:
                blocks.append(cur_block)

        return blocks

    def permute_block(self, block):
        """Randomly shuffle a block of node labels and return a swap mapping."""
        orig = list(block)
        shuffled = list(orig)
        self.rng.shuffle(shuffled)
        return dict(zip(orig, shuffled, strict=True))

    def permute_one(self):
        """Generate one degree-matched permutation of input node heats."""
        permuted_scores = {}
        for block, heats in self._active_blocks:
            k = len(heats)
            chosen_idx = self.rng.choice(len(block), size=k, replace=False)
            for idx, heat in zip(chosen_idx, heats, strict=True):
                permuted_scores[block[int(idx)]] = float(heat)
        return permuted_scores

    def permute(self, iterations):
        """Generate a list of random degree-matched heat permutations."""
        return [self.permute_one() for _ in range(iterations)]

    def permute_matrix(self, iterations, node_order=None):
        """Generate all permutations directly into dense ``(N, P)`` arrays.

        Args:
            iterations: Number of permutations ``P``.
            node_order: Sequence of node names defining row order (defaults to
                ``sorted(self.degrees)``).

        Returns:
            Tuple ``(V_perm, up_masks)`` where ``V_perm`` has shape ``(N, P)``
            with float64 heats and ``up_masks`` has shape ``(N, P)`` bool
            marking exact permuted seed positions.
        """
        if node_order is None:
            node_order = sorted(self.degrees)
        node2idx = {node: i for i, node in enumerate(node_order)}
        n = len(node_order)
        p = int(iterations)

        V_perm = np.zeros((n, p), dtype=np.float64)
        up_masks = np.zeros((n, p), dtype=bool)
        if p == 0 or n == 0:
            return V_perm, up_masks

        col_arange = np.arange(p)
        for block, heats in self._active_blocks:
            block_indices = np.fromiter(
                (node2idx[node] for node in block),
                dtype=np.intp,
                count=len(block),
            )
            n_b = len(block_indices)
            k = len(heats)
            if k == 1:
                chosen = block_indices[self.rng.integers(0, n_b, size=p)]
                V_perm[chosen, col_arange] = heats[0]
                up_masks[chosen, col_arange] = True
            elif n_b <= 256:
                # Vectorized sampling without replacement via 2D random argpartition
                keys = self.rng.random((p, n_b))
                idx = np.argpartition(keys, k - 1, axis=1)[:, :k]
                chosen = block_indices[idx]  # shape (p, k)
                V_perm[chosen, col_arange[:, None]] = heats[None, :]
                up_masks[chosen, col_arange[:, None]] = True
            else:
                for col in range(p):
                    chosen = block_indices[
                        self.rng.choice(n_b, size=k, replace=False)
                    ]
                    V_perm[chosen, col] = heats
                    up_masks[chosen, col] = True

        return V_perm, up_masks
