"""Tests for Personalized PageRank diffusion (PprDiffuser)."""

from pathlib import Path

import numpy as np
import pytest
import networkx as nx

from tiedie import PprDiffuser
from tiedie.util import parse_net, parse_heats, normalize_heats


TEST_DIR = Path(__file__).parent / 'test_files'
TEST_PATHWAY = TEST_DIR / 'test.pathway.sif'
TEST_UPSTREAM = TEST_DIR / 'upstream.input'


class TestPprDiffuser:
    """Tests for sparse Personalized PageRank diffuser."""

    def test_get_labels_and_matches_networkx_pagerank(self) -> None:
        net = parse_net(str(TEST_PATHWAY))
        up_h, _ = parse_heats(str(TEST_UPSTREAM))
        up_h = normalize_heats(up_h)

        ppr = PprDiffuser(net, alpha=0.85, tol=1e-11, max_iter=300)
        G = nx.DiGraph([(u, v) for u, edges in net.items() for _, v in edges])

        assert ppr.get_labels() == set(G.nodes())

        pers = {n: up_h.get(n, 0.0) for n in G.nodes()}
        ref_fwd = nx.pagerank(G, alpha=0.85, personalization=pers, tol=1e-11)
        ref_rev = nx.pagerank(
            G.reverse(), alpha=0.85, personalization=pers, tol=1e-11
        )

        got_fwd = ppr.diffuse(up_h, reverse=False)
        got_rev = ppr.diffuse(up_h, reverse=True)

        assert sum(got_fwd.values()) == pytest.approx(1.0, rel=1e-9)
        assert sum(got_rev.values()) == pytest.approx(1.0, rel=1e-9)
        for n in G.nodes():
            assert got_fwd[n] == pytest.approx(ref_fwd[n], rel=1e-6, abs=1e-8)
            assert got_rev[n] == pytest.approx(ref_rev[n], rel=1e-6, abs=1e-8)

    def test_dangling_nodes_and_empty_personalization(self) -> None:
        net = {
            'A': {('-a>', 'B'), ('-a>', 'C')},
            'B': {('-a>', 'C')},
            'D': {('-a>', 'A')},  # C is dangling (out-degree 0)
        }
        ppr = PprDiffuser(net, alpha=0.85, tol=1e-12, max_iter=300)
        G = nx.DiGraph([('A', 'B'), ('A', 'C'), ('B', 'C'), ('D', 'A')])

        # Empty personalization falls back to uniform PageRank
        ref_unif = nx.pagerank(G, alpha=0.85, tol=1e-12)
        got_unif = ppr.diffuse({}, reverse=False)
        for n in G.nodes():
            assert got_unif[n] == pytest.approx(ref_unif[n], rel=1e-7, abs=1e-9)

    def test_diffuse_batch_matches_single(self) -> None:
        net = parse_net(str(TEST_PATHWAY))
        ppr = PprDiffuser(net, tol=1e-10)
        rng = np.random.default_rng(7)
        V = rng.random((ppr.num_nodes, 6))
        V[:, 0] = 0.0  # verify zero-column fallback in batch

        batched = ppr.diffuse_batch(V, reverse=False)
        assert batched.shape == V.shape
        assert np.allclose(batched.sum(axis=0), 1.0, atol=1e-9)

        for j in range(6):
            vec = {n: float(V[i, j]) for i, n in enumerate(ppr.node_order)}
            single = ppr.diffuse(vec, reverse=False)
            single_arr = np.array([single[n] for n in ppr.node_order])
            assert np.allclose(batched[:, j], single_arr, rtol=1e-8, atol=1e-9)

    def test_input_validation_rejects_bad_alpha_and_negative_weights(
        self,
    ) -> None:
        net = {'A': {('-a>', 'B')}}
        with pytest.raises(ValueError, match='alpha'):
            PprDiffuser(net, alpha=0.0)
        with pytest.raises(ValueError, match='alpha'):
            PprDiffuser(net, alpha=1.0)

        ppr = PprDiffuser(net)
        with pytest.raises(ValueError, match='non-negative'):
            ppr.diffuse({'A': 1.0, 'B': -0.5})

    def test_self_loops_skipped_and_nonconvergence_warns(self) -> None:
        # Isolated node with self-loop must behave as dangling, not absorbing sink
        net = {
            'A': {('-a>', 'B')},
            'B': {('-a>', 'A')},
            'D': {('-a>', 'D')},
        }
        ppr = PprDiffuser(net, alpha=0.85, tol=1e-10)
        res = ppr.diffuse({'A': 0.5, 'D': 0.5})
        assert sum(res.values()) == pytest.approx(1.0, rel=1e-9)
        # With D dangling (self-loop ignored), mass from D teleports to {A, D}
        assert res['A'] > 0.0 and res['B'] > 0.0

        # Tiny max_iter triggers RuntimeWarning instead of failing silently
        ppr_short = PprDiffuser(net, alpha=0.95, tol=1e-12, max_iter=2)
        with pytest.warns(RuntimeWarning, match='did not converge'):
            ppr_short.diffuse({'A': 1.0})

    def test_high_alpha_exact_linear_system_accuracy(self) -> None:
        """At alpha=0.98, PprDiffuser satisfies true L1 error < tol vs exact linear solve."""
        net = parse_net(str(TEST_PATHWAY))
        up_h, _ = parse_heats(str(TEST_UPSTREAM))
        alpha = 0.98
        tol = 1e-9

        ppr = PprDiffuser(net, alpha=alpha, tol=tol, max_iter=5000)
        got_dict = ppr.diffuse(up_h, reverse=False)
        got = np.array([got_dict[n] for n in ppr.node_order])

        v = np.array([float(up_h.get(n, 0.0)) for n in ppr.node_order])
        v /= v.sum()
        # Exact solution of (I - alpha * P) y = (1 - alpha) v, then normalize
        P_dense = ppr._P_fwd.toarray()
        y = np.linalg.solve(
            np.eye(ppr.num_nodes) - alpha * P_dense, (1.0 - alpha) * v
        )
        exact = y / y.sum()

        l1_err = float(np.abs(got - exact).sum())
        assert l1_err < tol
