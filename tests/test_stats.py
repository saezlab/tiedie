"""Tests for ProbDistance, Dist, and linkers modules."""

import numpy as np
import pytest
from scipy.stats import entropy

from tiedie import linkers
from tiedie.distance import ProbDistance
from tiedie.distributions import Dist


class TestProbDistance:
    """Tests for KL divergence metrics."""

    def test_proportional_distributions_have_zero_kl(self) -> None:
        assert (
            ProbDistance.get_kl_div({'A': 1, 'B': 1}, {'A': 2, 'B': 2}) == 0.0
        )
        assert (
            ProbDistance.get_sym_kl_div({'A': 1, 'B': 1}, {'A': 2, 'B': 2})
            == 0.0
        )

    def test_kl_matches_scipy_entropy_and_is_scale_invariant(self) -> None:
        v1 = {'A': 3.0, 'B': 1.0, 'C': 0.0}
        v2 = {'A': 1.0, 'B': 2.0, 'C': 1.0}
        eps = 1e-5
        got = ProbDistance.get_kl_div(v1, v2, epsilon=eps)

        p = np.array([3.0, 1.0, 0.0])
        p = p / p.sum() + eps
        p /= p.sum()
        q = np.array([1.0, 2.0, 1.0])
        q = q / q.sum() + eps
        q /= q.sum()
        assert got >= 0.0
        assert got == pytest.approx(float(entropy(p, q)), rel=1e-12)

        # PageRank scale vs TieDIE heat scale (1e-5x vs 1e4x) must yield identical KL
        assert ProbDistance.get_kl_div(
            {'A': 3e-5, 'B': 1e-5}, {'A': 300.0, 'B': 100.0}
        ) == pytest.approx(0.0, abs=1e-15)
        got_scaled = ProbDistance.get_kl_div(
            {k: v * 1e-4 for k, v in v1.items()},
            {k: v * 1e3 for k, v in v2.items()},
            epsilon=eps,
        )
        assert got_scaled == pytest.approx(got, rel=1e-12)


class TestDist:
    """Tests for Gaussian and log-normal background distributions."""

    def test_get_p_exact_without_shift_and_small_sd(self) -> None:
        d = Dist([0.0, 1e-4, -1e-4, 2e-4, -2e-4])
        assert d.get_p(d.mean) == pytest.approx(1.0, abs=1e-12)
        assert d.get_p(d.mean + 1.95996398454 * d.sd) == pytest.approx(
            0.05, rel=1e-5
        )
        assert d.get_z(d.mean) == pytest.approx(0.0, abs=1e-12)

    def test_zero_sd_guard(self) -> None:
        d = Dist([1.0, 1.0, 1.0])
        assert d.get_p(1.0) == 1.0
        assert d.get_p(2.0) == 0.0
        assert d.get_z(1.0) == 0.0
        assert d.get_z(2.0) == float('inf')

    def test_fit_log_norm_upper_and_lower_tails(self) -> None:
        bg = [0.01, 0.012, 0.015, 0.018, 0.02]
        p_upper = Dist.fit_log_norm(bg, 0.5, tail='upper')
        p_lower = Dist.fit_log_norm(bg, 0.5, tail='lower')
        assert p_upper < 1e-3
        assert p_upper + p_lower == pytest.approx(1.0, abs=1e-12)


class TestLinkersModule:
    """Tests for tiedie.linkers helpers and subnetwork extraction."""

    def test_get_product_treats_missing_genes_as_zero(self) -> None:
        diffused = {
            's1': {'A': 0.5, 'B': 0.4},
            's2': {'A': 0.2, 'C': 0.8},
        }
        prod = linkers.get_product(diffused)
        assert prod['A'] == pytest.approx(0.1)
        assert prod['B'] == 0.0
        assert prod['C'] == 0.0

    def test_get_min_and_max_heats_union_semantics(self) -> None:
        diffused = {
            's1': {'G': 0.9, 'ONLY1': 0.8},
            's2': {'G': 0.5},
            's3': {'G': 0.1},
        }
        assert linkers.get_min_heats(2, diffused)['G'] == pytest.approx(0.5)
        assert linkers.get_min_heats(3, diffused)['G'] == pytest.approx(0.1)
        # get_max_heats always returns true union maximum across sets
        assert linkers.get_max_heats(1, diffused)['G'] == pytest.approx(0.9)
        assert linkers.get_max_heats(2, diffused)['G'] == pytest.approx(0.9)
        assert linkers.get_max_heats(3, diffused)['G'] == pytest.approx(0.9)
        assert linkers.get_max_heats(1, diffused)['ONLY1'] == pytest.approx(0.8)

    def test_multimodality_linker_score_bounds_and_union_invariant(
        self,
    ) -> None:
        """For M=3 and M=4 modalities and every k in 1..M, min<=max and 0<=score<=1."""
        rng = np.random.default_rng(55)
        genes = [f'G{i}' for i in range(15)]
        for m in (3, 4):
            diff = {
                f'm{j}': {
                    g: float(rng.random()) for g in genes if rng.random() > 0.2
                }
                for j in range(m)
            }
            inputs = {f'm{j}': {genes[j]: 1.0} for j in range(m)}
            for k in range(1, m + 1):
                mins = linkers.get_min_heats(k, diff)
                maxs = linkers.get_max_heats(k, diff)
                for g in mins:
                    assert mins[g] <= maxs[g] + 1e-15
                score, size_frac = linkers.linker_score(
                    inputs, mins, cutoff=0.2, size=1.0, max_heats=maxs
                )
                assert 0.0 <= score <= 1.0
                assert size_frac >= 0.0

    def test_extract_subnetwork_scale_invariant_and_linker_score(self) -> None:
        net = {
            's1': {('-t>', 't1')},
            's2': {('-t>', 't2')},
            't2': {('-t>', 'e1')},
        }
        inp = {'source': {'s1': 0.01, 's2': 0.5}, 'target': {'e1': 0.49}}
        diff = {
            'source': {'s1': 0.05, 's2': 0.4, 't2': 0.2, 'e1': 0.1},
            'target': {'e1': 0.4, 't2': 0.3, 't1': 0.1, 's2': 0.1},
        }
        sub1, nodes1, _, c1 = linkers.extract_subnetwork(
            net, inp, diff, 0.25, {}
        )
        diff_scaled = {
            k: {g: v * 1e-6 for g, v in d.items()} for k, d in diff.items()
        }
        sub2, nodes2, _, c2 = linkers.extract_subnetwork(
            net, inp, diff_scaled, 0.25, {}
        )
        assert sub1 == sub2
        assert nodes1 == nodes2
        assert c2 == pytest.approx(c1 * 1e-6)

        maxs = linkers.get_max_heats(2, diff)
        mins = linkers.get_min_heats(2, diff)
        score, _ = linkers.linker_score(inp, mins, c1, 0.25, max_heats=maxs)
        assert 0.0 < score <= 1.0

        # Zero-heat disconnected inputs must yield cutoff=inf (not 0.0)
        diff_zero = {
            'source': {'s1': 0.8, 't1': 0.2},
            'target': {'e1': 0.8, 't2': 0.2},
        }
        _sub_z, _nodes_z, _, c_z = linkers.extract_subnetwork(
            net, inp, diff_zero, 1.0, {}
        )
        assert c_z == float('inf')
