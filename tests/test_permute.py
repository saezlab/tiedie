"""Tests for degree-stratified NetBalancedPermuter."""

from pathlib import Path

import numpy as np
import pytest
import networkx as nx

from tiedie import PprDiffuser, ScipyKernel, NetBalancedPermuter
from tiedie.util import (
    parse_net,
    parse_heats,
    find_linker_cutoff,
    find_linker_cutoff_batch,
)


TEST_DIR = Path(__file__).parent / 'test_files'
TEST_PATHWAY = TEST_DIR / 'test.pathway.sif'
GBM_PATHWAY = TEST_DIR / 'gbm_pathway.sif'
TEST_UPSTREAM = TEST_DIR / 'upstream.input'
GBM_UPSTREAM = TEST_DIR / 'gbm_upstream.input'


class TestNetBalancedPermuter:
    """Tests for NetBalancedPermuter correctness and reproducibility."""

    def test_no_tail_nodes_dropped_on_test_pathway(self) -> None:
        """P16 (low-degree trailing block node) must never be dropped."""
        net = parse_net(str(TEST_PATHWAY))
        up_h, _ = parse_heats(str(TEST_UPSTREAM))
        expected_total = sum(up_h.values())

        perm = NetBalancedPermuter(net, up_h, seed=42)
        samples = perm.permute(100)

        assert len(samples) == 100
        for sample in samples:
            assert len(sample) == len(up_h)
            assert sum(sample.values()) == pytest.approx(expected_total)
            assert sorted(sample.values()) == pytest.approx(
                sorted(up_h.values())
            )

    def test_small_network_where_10x_input_exceeds_nodes(self) -> None:
        """When 10 * |S| > N, permuter must fall back to a single full block."""
        net = {
            'A': {('-a>', 'B')},
            'B': {('-a>', 'C')},
            'C': {('-a>', 'D')},
            'D': {('-a>', 'E')},
        }
        up_h = {'A': 10.0, 'C': 20.0}  # 10 * 2 = 20 > 5 nodes
        perm = NetBalancedPermuter(net, up_h, seed=0)

        for sample in perm.permute(25):
            assert len(sample) == 2
            assert sum(sample.values()) == pytest.approx(30.0)

    def test_seed_reproducibility_and_permute_matrix(self) -> None:
        net = parse_net(str(TEST_PATHWAY))
        up_h, _ = parse_heats(str(TEST_UPSTREAM))
        node_order = sorted(
            {n for s, edges in net.items() for n in [s, *(t for _, t in edges)]}
        )

        p1 = NetBalancedPermuter(net, up_h, seed=99)
        p2 = NetBalancedPermuter(net, up_h, seed=99)

        V1, M1 = p1.permute_matrix(30, node_order=node_order)
        V2, M2 = p2.permute_matrix(30, node_order=node_order)

        assert np.array_equal(V1, V2)
        assert np.array_equal(M1, M2)
        assert V1.shape == (len(node_order), 30)
        assert np.all(M1.sum(axis=0) == len(up_h))
        assert np.allclose(V1.sum(axis=0), sum(up_h.values()))

    def test_degree_stratification_preserves_blocks(self) -> None:
        """Nodes in high-degree block stay within high-degree block when N >> 10*|S|."""
        # Build a 60-node graph: 1 hub-like clique + a long chain
        net = {}
        # High-degree nodes n0..n19
        for i in range(20):
            net[f'H{i}'] = {('-a>', f'H{(i + k) % 20}') for k in range(1, 6)}
        # Low-degree chain L0..L39
        for i in range(39):
            net[f'L{i}'] = {('-a>', f'L{i + 1}')}

        up_h = {'H0': 10.0, 'L20': 5.0}
        perm = NetBalancedPermuter(net, up_h, seed=1)
        # All 20 degree-10 hubs stay together in block 0; all 40 chain nodes in block 1
        assert len(perm.blocks) == 2

        high_block = set(perm.blocks[0])
        assert high_block == {f'H{i}' for i in range(20)}
        low_block = set(perm.blocks[1])
        assert low_block == {f'L{i}' for i in range(40)}

        for sample in perm.permute(50):
            high_nodes = [n for n, h in sample.items() if h == 10.0]
            low_nodes = [n for n, h in sample.items() if h == 5.0]
            assert len(high_nodes) == 1 and high_nodes[0] in high_block
            assert len(low_nodes) == 1 and low_nodes[0] in low_block

    def test_stratifies_test_pathway_into_multiple_degree_blocks(self) -> None:
        """Real pathways and synthetic N<20*|S| graphs must NOT collapse to 1 block."""
        for sif_path, up_path in [
            (TEST_PATHWAY, TEST_UPSTREAM),
            (GBM_PATHWAY, GBM_UPSTREAM),
        ]:
            net = parse_net(str(sif_path))
            up_h, _ = parse_heats(str(up_path))
            perm = NetBalancedPermuter(net, up_h, seed=42)
            assert len(perm.blocks) >= 3
            assert sum(len(b) for b in perm.blocks) == len(perm.degrees)

        # Synthetic scale-free graph with N=1000, |S|=80 (N < 20 * |S|)
        G = nx.barabasi_albert_graph(1000, 3, seed=7)
        rng = np.random.default_rng(7)
        net_sf = {}
        for u, v in G.edges():
            net_sf.setdefault(f'N{u}', set()).add(('-a>', f'N{v}'))
        deg_sorted = [
            f'N{u}' for u, _ in sorted(G.degree(), key=lambda x: -x[1])
        ]
        # Sample 20 seeds from top-10% hubs and 60 from bottom-50% leaves
        top_sample = rng.choice(deg_sorted[:100], size=20, replace=False)
        bot_sample = rng.choice(deg_sorted[500:], size=60, replace=False)
        seeds = {str(n): 10.0 for n in [*top_sample, *bot_sample]}
        perm_sf = NetBalancedPermuter(net_sf, seeds, seed=7)
        assert len(perm_sf.blocks) > 1

        orig_mean_deg = float(np.mean([perm_sf.degrees[n] for n in seeds]))
        sample_means = [
            float(np.mean([perm_sf.degrees[n] for n in s]))
            for s in perm_sf.permute(30)
        ]
        # Degree-stratified swaps must closely preserve mean seed degree
        assert float(np.mean(sample_means)) == pytest.approx(
            orig_mean_deg, rel=0.15
        )

    def test_null_model_type1_error_calibration_under_h0(self) -> None:
        """Under H0 (hub sources, independent random targets), p-values are calibrated."""
        G = nx.barabasi_albert_graph(180, 3, seed=13)
        rng = np.random.default_rng(13)
        net = {}
        for u, v in G.edges():
            # Orient randomly so directed graph has both hubs and sinks
            if rng.random() < 0.5:
                net.setdefault(f'G{u}', set()).add(('-a>', f'G{v}'))
            else:
                net.setdefault(f'G{v}', set()).add(('-a>', f'G{u}'))

        nodes = sorted(
            {n for s, edges in net.items() for n in [s, *(t for _, t in edges)]}
        )
        sk = ScipyKernel(net)
        ppr = PprDiffuser(net, tol=1e-7)

        # Sample 8 hub seeds randomly from the top-40 degree tier (exchangeable under H0)
        undir_deg = [
            n
            for n, _ in sorted(
                NetBalancedPermuter(
                    net, {}, degree_mode='undirected'
                ).degrees.items(),
                key=lambda kv: -kv[1],
            )
        ]
        n_trials = 30
        n_perms = 40
        for diffuser, deg_mode in [(sk, 'undirected'), (ppr, 'out')]:
            node_order = diffuser.node_order
            pvals = []
            for trial in range(n_trials):
                src_nodes = rng.choice(undir_deg[:40], size=8, replace=False)
                hub_seeds = {str(n): 100.0 for n in src_nodes}
                tgt_nodes = rng.choice(nodes, size=6, replace=False)
                down_heats = {str(n): 100.0 for n in tgt_nodes}

                h_up = diffuser.diffuse(hub_seeds, reverse=False)
                h_down = diffuser.diffuse(down_heats, reverse=True)
                _, obs_score = find_linker_cutoff(
                    hub_seeds, down_heats, h_up, h_down, 1.0
                )

                perm = NetBalancedPermuter(
                    net, hub_seeds, seed=101 + trial, degree_mode=deg_mode
                )
                V_perm, up_masks = perm.permute_matrix(
                    n_perms, node_order=node_order
                )
                H_up_perm = diffuser.diffuse_batch(V_perm, reverse=False)
                h_down_arr = np.array([h_down[n] for n in node_order])
                down_mask = np.array([n in down_heats for n in node_order])
                _, perm_scores = find_linker_cutoff_batch(
                    H_up_perm, h_down_arr, up_masks, down_mask, 1.0
                )
                p = (int(np.count_nonzero(perm_scores >= obs_score)) + 1.0) / (
                    n_perms + 1.0
                )
                pvals.append(p)

            fpr = float(np.mean(np.array(pvals) < 0.05))
            # Under H0, false-positive rate must not be systematically inflated
            assert fpr <= 0.20, (
                f'{diffuser.__class__.__name__} H0 FPR={fpr:.2f}'
            )
            assert 0.20 <= float(np.median(pvals)) <= 0.85

    def test_out_degree_mode_separates_sinks_from_hubs(self) -> None:
        """Under degree_mode='out', pure sinks (d_out=0) are separated from upstream hubs."""
        net = {}
        # 12 upstream hubs (d_out=5) + 12 pure sinks (d_out=0, d_in=5)
        for i in range(12):
            net[f'HUB{i}'] = {('-a>', f'SINK{(i + k) % 12}') for k in range(5)}
        perm = NetBalancedPermuter(
            net, {'HUB0': 10.0}, seed=0, block_multiple=10, degree_mode='out'
        )
        assert len(perm.blocks) >= 2
        hub_block = next(b for b in perm.blocks if 'HUB0' in b)
        assert all(n.startswith('HUB') for n in hub_block)

    def test_simple_undirected_degrees_ignore_self_loops_and_parallel_edges(
        self,
    ) -> None:
        net = {
            'A': {('-a>', 'A'), ('-a>', 'B'), ('-t>', 'B')},
            'B': {('-a>', 'A'), ('-a>', 'C')},
            'D': {('-a>', 'D')},
        }
        perm = NetBalancedPermuter(net, {'A': 1.0}, seed=0)
        assert perm.degrees == {'A': 1, 'B': 2, 'C': 1, 'D': 0}
