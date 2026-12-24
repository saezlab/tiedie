"""Tests for utility parsing, cutoff, subgraph, and helper functions."""

from pathlib import Path

import numpy as np
import pytest

from tiedie import Kernel
from tiedie.util import (
    run_pcst,
    parse_net,
    parse_heats,
    sample_heats,
    get_max_heats,
    get_min_heats,
    random_subnet,
    filter_linkers,
    normalize_heats,
    connected_subnets,
    get_network_nodes,
    find_linker_cutoff,
    score_linkers_multi,
    map_ugraph_to_network,
    find_linker_cutoff_batch,
)


TEST_DIR = Path(__file__).parent / 'test_files'
TEST_KERNEL = TEST_DIR / 'kernel.tab'
TEST_UPSTREAM = TEST_DIR / 'upstream.input'
TEST_DOWNSTREAM = TEST_DIR / 'downstream.input'
REGRESSION_SCORE = TEST_DIR / 'REGRESSION' / 'score.txt'


class TestUtilFunctions:
    """Tests for utility parsing, normalization, and sampling functions."""

    def test_parse_heats_3col_and_2col_with_filtering(
        self, tmp_path: Path
    ) -> None:
        heat_file = tmp_path / 'test.heats'
        heat_file.write_text('A\t10\t+\n\nB\t20\t-\nOUT\t5\t+\n')

        heats, signs = parse_heats(str(heat_file), network_nodes={'A', 'B'})
        assert heats == {'A': 10.0, 'B': 20.0}
        assert signs == {'A': '+', 'B': '-'}

        heat_2col = tmp_path / 'test2.heats'
        heat_2col.write_text('A\t10\nOUT\t5\n')
        heats2, signs2 = parse_heats(str(heat_2col), network_nodes={'A'})
        assert heats2 == {'A': 10.0}
        assert signs2 == {}

    def test_parse_heats_rejects_malformed_lines(self, tmp_path: Path) -> None:
        bad_cols = tmp_path / 'bad.heats'
        bad_cols.write_text('A\t10\t+\tEXTRA\n')
        with pytest.raises(ValueError, match='expected 2 or 3'):
            parse_heats(str(bad_cols))

        bad_sign = tmp_path / 'bad_sign.heats'
        bad_sign.write_text('A\t10\t*\n')
        with pytest.raises(ValueError, match='invalid value for heat sign'):
            parse_heats(str(bad_sign))

    def test_parse_net_and_get_network_nodes(self, tmp_path: Path) -> None:
        net_file = tmp_path / 'test.sif'
        net_file.write_text('A\t-a>\tB\n\nB\t-t|\tC\n')

        network = parse_net(str(net_file))
        assert 'A' in network
        assert ('-a>', 'B') in network['A']
        assert get_network_nodes(network) == {'A', 'B', 'C'}

    def test_normalize_heats_and_zero_guard(self) -> None:
        normalized = normalize_heats({'A': 100.0, 'B': -100.0})
        assert sum(abs(v) for v in normalized.values()) == pytest.approx(1000.0)
        assert normalize_heats({'A': 0.0, 'B': 0.0}) == {'A': 0.0, 'B': 0.0}

    def test_random_subnet_and_sample_heats_py311_safe(self) -> None:
        net = {'A': {('-a>', 'B')}, 'B': {('-a>', 'C')}, 'C': {('-a>', 'D')}}
        sub = random_subnet(net, 2)
        assert len(sub) == 2

        heats = {'A': 1.0, 'B': 2.0, 'C': 3.0, 'D': 4.0, 'E': 5.0}
        sampled = sample_heats(heats)
        assert len(sampled) == 4

    def test_run_pcst_raises_clear_not_implemented(self) -> None:
        with pytest.raises(NotImplementedError, match='removed in TieDIE v2'):
            run_pcst({}, {}, [], 'dummy.sif')


class TestCutoffsAndSubnetworks:
    """Tests for scale-invariant cutoffs, filtering, and largest-component extraction."""

    def test_cutoff_matches_regression_and_is_scale_invariant(self) -> None:
        k = Kernel(str(TEST_KERNEL))
        up_h, _ = parse_heats(str(TEST_UPSTREAM))
        down_h, _ = parse_heats(str(TEST_DOWNSTREAM))
        up_d = k.diffuse(normalize_heats(up_h))
        down_d = k.diffuse(normalize_heats(down_h))

        expected_score = float(REGRESSION_SCORE.read_text().strip())
        cutoff, score = find_linker_cutoff(up_h, down_h, up_d, down_d, 1.0)
        assert score == pytest.approx(expected_score, rel=1e-9)

        # PageRank scale (1e-6x) and large scale (1e6x) must yield identical score
        for scale in (1e-6, 1e-3, 1e6):
            up_s = {n: v * scale for n, v in up_d.items()}
            down_s = {n: v * scale for n, v in down_d.items()}
            c_s, s_s = find_linker_cutoff(up_h, down_h, up_s, down_s, 1.0)
            assert s_s == pytest.approx(score, rel=1e-12)
            assert c_s == pytest.approx(cutoff * scale, rel=1e-12)

            filtered_orig, _ = filter_linkers(up_d, down_d, cutoff)
            filtered_scaled, _ = filter_linkers(up_s, down_s, c_s)
            assert set(filtered_orig) == set(filtered_scaled)

    def test_cutoff_edge_cases_and_single_source(self) -> None:
        # size=0 returns inf cutoff and 0 score
        c0, s0 = find_linker_cutoff(
            {'A'}, {'B'}, {'A': 1.0, 'B': 1.0}, {'A': 1.0, 'B': 1.0}, 0.0
        )
        assert c0 == float('inf')
        assert s0 == 0.0

        # Requested size exceeds available non-input nodes -> no None/crash
        c_big, s_big = find_linker_cutoff(
            {'A'},
            {'B'},
            {'A': 1.0, 'B': 0.5, 'C': 0.2},
            {'A': 0.5, 'B': 1.0, 'C': 0.3},
            10.0,
        )
        assert c_big == pytest.approx(0.2)
        assert s_big == pytest.approx(1.0 / 3.0)

        # Single-source mode + filter_linkers respects cutoff
        c_single, _ = find_linker_cutoff(
            {'A'}, set(), {'A': 1.0, 'B': 0.5, 'C': 0.1}, None, 1.0
        )
        filtered, _ = filter_linkers(
            {'A': 1.0, 'B': 0.5, 'C': 0.1}, None, c_single
        )
        assert set(filtered) == {'A', 'B', 'C'}

        filtered_high, _ = filter_linkers(
            {'A': 1.0, 'B': 0.5, 'C': 0.1}, None, 0.4
        )
        assert set(filtered_high) == {'A', 'B'}

    def test_find_linker_cutoff_batch_matches_scalar(self) -> None:
        rng = np.random.default_rng(11)
        n, p = 40, 15
        nodes = [f'G{i}' for i in range(n)]
        H_up = rng.random((n, p))
        h_down = rng.random(n)
        up_masks = np.zeros((n, p), dtype=bool)
        for j in range(p):
            up_masks[rng.choice(n, size=4, replace=False), j] = True
        down_mask = np.zeros(n, dtype=bool)
        down_mask[:3] = True

        cutoffs, scores = find_linker_cutoff_batch(
            H_up, h_down, up_masks, down_mask, 1.0
        )
        down_set = {nodes[i] for i in np.flatnonzero(down_mask)}
        down_dict = {nodes[i]: float(h_down[i]) for i in range(n)}
        for j in range(p):
            up_set = {nodes[i] for i in np.flatnonzero(up_masks[:, j])}
            up_dict = {nodes[i]: float(H_up[i, j]) for i in range(n)}
            cj, sj = find_linker_cutoff(
                up_set, down_set, up_dict, down_dict, 1.0
            )
            assert cutoffs[j] == pytest.approx(cj, rel=1e-12)
            assert scores[j] == pytest.approx(sj, rel=1e-12)

    def test_score_linkers_multi_uses_union_denominator(self) -> None:
        inputs = {'up': {'A': 1.0}, 'down': {'Z': 1.0}}
        mins = {'A': 0.1, 'Z': 0.1, 'L1': 0.5, 'X': 0.05}
        maxs = {'A': 1.0, 'Z': 1.0, 'L1': 0.6, 'X': 0.7}
        score, size_frac = score_linkers_multi(
            inputs, mins, cutoff=0.5, size=1.0, max_heats=maxs
        )
        # connecting = {L1} (1), union at >=0.5 = {A, Z, L1, X} (4)
        assert score == pytest.approx(1.0 / 4.0)
        assert size_frac == pytest.approx(0.5)

    def test_connected_subnets_selects_largest_component_deterministically(
        self,
    ) -> None:
        # Small 2-node component vs larger 4-node component
        net = {
            'SMALL1': {('-a>', 'SMALL2')},
            'BIG1': {('-a>', 'BIG2')},
            'BIG2': {('-a>', 'BIG3')},
            'BIG3': {('-a>', 'BIG4')},
        }
        edges = connected_subnets(
            net, {'SMALL1', 'SMALL2', 'BIG1', 'BIG2', 'BIG3', 'BIG4'}
        )
        assert edges == {('BIG1', 'BIG2'), ('BIG2', 'BIG3'), ('BIG3', 'BIG4')}

        mapped = map_ugraph_to_network(edges, net)
        assert mapped == {
            'BIG1': {('-a>', 'BIG2')},
            'BIG2': {('-a>', 'BIG3')},
            'BIG3': {('-a>', 'BIG4')},
        }

    def test_disconnected_zero_heat_cutoff_does_not_pull_entire_network(
        self,
    ) -> None:
        """Zero-heat disconnected components must return (inf, 0.0), not tau=0."""
        # Component 1: A - X - Y (up heat only); Component 2: B - P - Q (down heat only)
        up_d = {'A': 0.8, 'X': 0.15, 'Y': 0.05, 'B': 0.0, 'P': 0.0, 'Q': 0.0}
        down_d = {'A': 0.0, 'X': 0.0, 'Y': 0.0, 'B': 0.8, 'P': 0.15, 'Q': 0.05}

        cutoff, score = find_linker_cutoff({'A'}, {'B'}, up_d, down_d, 1.0)
        assert cutoff == float('inf')
        assert score == 0.0
        filtered, _ = filter_linkers(up_d, down_d, cutoff)
        assert filtered == []

        # Same check in batched form
        nodes = sorted(up_d)
        H_up = np.array([[up_d[n]] for n in nodes])
        h_down = np.array([down_d[n] for n in nodes])
        up_m = np.array([[n == 'A'] for n in nodes])
        down_m = np.array([n == 'B' for n in nodes])
        cutoffs, scores = find_linker_cutoff_batch(
            H_up, h_down, up_m, down_m, 1.0
        )
        assert cutoffs[0] == float('inf')
        assert scores[0] == 0.0

        # Single-source zero-heat non-source nodes also return (inf, 0.0)
        c_s, s_s = find_linker_cutoff(
            {'A'}, set(), {'A': 1.0, 'B': 0.0, 'C': 0.0}, None, 1.0
        )
        assert c_s == float('inf')
        assert s_s == 0.0

    def test_connected_subnets_retains_parallel_bridges_and_rejects_islands(
        self,
    ) -> None:
        """Retains all S<->T bridging components and returns empty if none bridge."""
        net = {
            # 4-node upstream-only cluster (must be excluded)
            'U1': {('-a>', 'U2')},
            'U2': {('-a>', 'U3')},
            'U3': {('-a>', 'U4')},
            # Bridging component 1: U5 -> B1 -> D1
            'U5': {('-a>', 'B1')},
            'B1': {('-a>', 'D1')},
            # Parallel bridging component 2: U6 -> D2
            'U6': {('-a>', 'D2')},
        }
        all_nodes = {'U1', 'U2', 'U3', 'U4', 'U5', 'B1', 'D1', 'U6', 'D2'}
        edges = connected_subnets(
            net, all_nodes, seed_sets=({'U1', 'U5', 'U6'}, {'D1', 'D2'})
        )
        assert edges == {('U5', 'B1'), ('B1', 'D1'), ('U6', 'D2')}

        # When no component bridges both seed sets, return empty set (never a single-sided island)
        disconnected = {
            'U1': {('-a>', 'U2')},
            'U2': {('-a>', 'U3')},
            'D1': {('-a>', 'D2')},
        }
        assert (
            connected_subnets(
                disconnected,
                {'U1', 'U2', 'U3', 'D1', 'D2'},
                seed_sets=({'U1'}, {'D1'}),
            )
            == set()
        )

    def test_util_get_min_and_max_heats_treat_missing_as_zero(self) -> None:
        diff = {'s1': {'A': 0.5, 'B': 0.4}, 's2': {'A': 0.2, 'C': 0.8}}
        assert get_min_heats(diff) == {'A': 0.2, 'B': 0.0, 'C': 0.0}
        assert get_max_heats(diff) == {'A': 0.5, 'B': 0.4, 'C': 0.8}
