"""Tests for heat diffusion kernel functionality."""

from pathlib import Path

import numpy as np
import pytest

from tiedie import Kernel, ScipyKernel
from tiedie.util import parse_net, parse_heats


TEST_DIR = Path(__file__).parent / 'test_files'
TEST_PATHWAY = TEST_DIR / 'test.pathway.sif'
TEST_KERNEL = TEST_DIR / 'kernel.tab'
TEST_INPUT = TEST_DIR / 'upstream.input'
TEST_DIFFUSED_SOLN = TEST_DIR / 'upstream.diffused'


class TestScipyKernel:
    """Tests for on-the-fly sparse Laplacian heat diffusion."""

    def test_diffuse_heat_conservation_and_regression(self) -> None:
        input_heats, _ = parse_heats(str(TEST_INPUT))
        expected, _ = parse_heats(str(TEST_DIFFUSED_SOLN))

        diffuser = ScipyKernel(str(TEST_PATHWAY))
        diffused = diffuser.diffuse(input_heats, reverse=False)

        assert len(diffused) == 116
        assert sum(diffused.values()) == pytest.approx(
            sum(input_heats.values()), rel=1e-10
        )
        assert all(v >= 0.0 for v in diffused.values())
        for node, exp_val in expected.items():
            assert diffused[node] == pytest.approx(exp_val, rel=1e-6, abs=1e-9)

    def test_accepts_parsed_network_dict(self) -> None:
        net = parse_net(str(TEST_PATHWAY))
        input_heats, _ = parse_heats(str(TEST_INPUT))

        from_file = ScipyKernel(str(TEST_PATHWAY)).diffuse(input_heats)
        from_dict = ScipyKernel(net).diffuse(input_heats)

        assert from_file == pytest.approx(from_dict, rel=1e-12, abs=1e-15)

    def test_self_loops_preserve_heat_conservation(self) -> None:
        net = {
            'A': {('-a>', 'A'), ('-a>', 'B')},
            'B': {('-a>', 'C')},
            'D': {('-a>', 'D')},  # isolated node with only a self-loop
        }
        diffuser = ScipyKernel(net)
        assert diffuser.get_labels() == {'A', 'B', 'C', 'D'}
        # Row sums of graph Laplacian must be strictly zero
        row_sums = np.asarray(diffuser.laplacian.sum(axis=1)).ravel()
        assert np.allclose(row_sums, 0.0, atol=1e-12)

        diffused = diffuser.diffuse({'A': 50.0, 'D': 25.0})
        assert sum(diffused.values()) == pytest.approx(75.0, rel=1e-12)
        assert diffused['D'] == pytest.approx(25.0, rel=1e-12)

    def test_diffuse_batch_matches_single(self) -> None:
        diffuser = ScipyKernel(str(TEST_PATHWAY))
        rng = np.random.default_rng(123)
        V = rng.random((diffuser.nrows, 5))

        batched = diffuser.diffuse_batch(V)
        assert batched.shape == V.shape
        for j in range(5):
            vec = {n: float(V[i, j]) for i, n in enumerate(diffuser.node_order)}
            single = diffuser.diffuse(vec)
            single_arr = np.array([single[n] for n in diffuser.node_order])
            assert np.allclose(
                batched[:, j], single_arr, rtol=1e-12, atol=1e-14
            )

    def test_lazy_kernel_property_matches_expm_multiply(self) -> None:
        net = {'A': {('-a>', 'B')}, 'B': {('-a>', 'C')}}
        diffuser = ScipyKernel(net)
        assert diffuser._kernel is None
        d_action = diffuser.diffuse({'A': 10.0})
        K = diffuser.kernel
        assert K.shape == (3, 3)
        d_mat = diffuser.diffuse({'A': 10.0})
        assert d_action == pytest.approx(d_mat, rel=1e-12, abs=1e-14)


class TestPrecomputedKernel:
    """Tests for pre-computed kernel diffusion."""

    def test_load_dimensions_and_diffuse(self) -> None:
        input_heats, _ = parse_heats(str(TEST_INPUT))
        diffuser = Kernel(str(TEST_KERNEL))

        assert diffuser.nrows[str(TEST_KERNEL)] == 116
        assert diffuser.ncols[str(TEST_KERNEL)] == 116
        assert len(diffuser.get_labels()) == 116

        diffused = diffuser.diffuse(input_heats, reverse=False)
        assert len(diffused) == 116
        assert all(v >= 0.0 for v in diffused.values())

    def test_kernel_consistency_tight_tolerance(self) -> None:
        input_heats, _ = parse_heats(str(TEST_INPUT))

        scipy_diffused = ScipyKernel(str(TEST_PATHWAY)).diffuse(input_heats)
        kernel_diffused = Kernel(str(TEST_KERNEL)).diffuse(input_heats)

        assert set(scipy_diffused) == set(kernel_diffused)
        for node in scipy_diffused:
            assert scipy_diffused[node] == pytest.approx(
                kernel_diffused[node], rel=1e-6, abs=1e-9
            )

    def test_reverse_uses_transpose_for_asymmetric_kernel(
        self, tmp_path: Path
    ) -> None:
        kfile = tmp_path / 'asym.tab'
        kfile.write_text('KEY\tA\tB\nA\t0.9\t0.1\nB\t0.4\t0.6\n')
        diffuser = Kernel(str(kfile))
        fwd = diffuser.diffuse({'A': 1.0, 'B': 0.0}, reverse=False)
        rev = diffuser.diffuse({'A': 1.0, 'B': 0.0}, reverse=True)

        assert fwd['A'] == pytest.approx(0.9)
        assert fwd['B'] == pytest.approx(0.4)
        assert rev['A'] == pytest.approx(0.9)
        assert rev['B'] == pytest.approx(0.1)

        V = np.array([[1.0, 0.0], [0.0, 1.0]])
        B_rev = diffuser.diffuse_batch(V, reverse=True)
        assert B_rev[0, 0] == pytest.approx(0.9)
        assert B_rev[1, 0] == pytest.approx(0.1)

    def test_multi_kernel_and_permuted_row_alignment(
        self, tmp_path: Path
    ) -> None:
        """Colon-separated multi-kernel sums constituent kernels and aligns permuted rows."""
        k1 = tmp_path / 'k1.tab'
        k1.write_text('KEY\tA\tB\nA\t0.8\t0.2\nB\t0.1\t0.9\n')
        # Permuted row order (B before A) must align identically to (A, B)
        k2 = tmp_path / 'k2.tab'
        k2.write_text('KEY\tA\tB\nB\t0.3\t0.7\nA\t0.6\t0.4\n')

        d1 = Kernel(str(k1))
        d2 = Kernel(str(k2))
        d_both = Kernel(f'{k1}:{k2}')

        vec = {'A': 2.0, 'B': 5.0}
        for rev in (False, True):
            r1 = d1.diffuse(vec, reverse=rev)
            r2 = d2.diffuse(vec, reverse=rev)
            rb = d_both.diffuse(vec, reverse=rev)
            for node in ('A', 'B'):
                assert rb[node] == pytest.approx(r1[node] + r2[node], rel=1e-12)

        # Also exercise sparse-dense SpMM path in diffuse_batch
        V = np.zeros((2, 10))
        V[0, 0] = 2.0
        V[1, 0] = 5.0
        B_both = d_both.diffuse_batch(V, reverse=False)
        B_1 = d1.diffuse_batch(V, reverse=False)
        B_2 = d2.diffuse_batch(V, reverse=False)
        assert np.allclose(B_both, B_1 + B_2, rtol=1e-12)
