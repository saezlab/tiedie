"""End-to-end CLI tests covering all TieDIE flags and edge cases."""

from pathlib import Path

import pytest

from tiedie.cli import main, extract_subnetwork


TEST_DIR = Path(__file__).parent / 'test_files'
TEST_PATHWAY = TEST_DIR / 'test.pathway.sif'
TEST_KERNEL = TEST_DIR / 'kernel.tab'
TEST_UPSTREAM = TEST_DIR / 'upstream.input'
TEST_DOWNSTREAM = TEST_DIR / 'downstream.input'
TEST_DE = TEST_DIR / 'de.input'
REGRESSION_DIR = TEST_DIR / 'REGRESSION'
REGRESSION_SCORE = REGRESSION_DIR / 'score.txt'


class TestTieDIECLI:
    """End-to-end CLI integration tests."""

    def test_default_heat_kernel_and_seed_determinism(
        self, tmp_path: Path
    ) -> None:
        out1 = tmp_path / 'nested' / 'run1'
        out2 = tmp_path / 'nested' / 'run2'
        common = [
            '-n',
            str(TEST_PATHWAY),
            '-u',
            str(TEST_UPSTREAM),
            '-d',
            str(TEST_DOWNSTREAM),
            '-p',
            '25',
            '--seed',
            '42',
        ]
        main([*common, '--output_folder', str(out1)])
        main([*common, '--output_folder', str(out2)])

        expected_score = float(REGRESSION_SCORE.read_text().strip())
        score1 = float((out1 / 'score.txt').read_text().strip())
        assert score1 == pytest.approx(expected_score, rel=1e-5)

        # Deterministic outputs with same --seed
        assert (out1 / 'permuted_scores.txt').read_text() == (
            out2 / 'permuted_scores.txt'
        ).read_text()
        assert (out1 / 'report.txt').read_text() == (
            out2 / 'report.txt'
        ).read_text()
        assert (out1 / 'tiedie.sif').exists()
        assert (out1 / 'tiedie.cn.sif').exists()
        assert (out1 / 'node.stats').exists()
        assert (out1 / 'heats.NA').exists()
        assert (out1 / 'node_types.NA').exists()

    def test_precomputed_kernel_flag(self, tmp_path: Path) -> None:
        out = tmp_path / 'kernel_run'
        main(
            [
                '-n',
                str(TEST_PATHWAY),
                '-u',
                str(TEST_UPSTREAM),
                '-d',
                str(TEST_DOWNSTREAM),
                '-k',
                str(TEST_KERNEL),
                '-p',
                '15',
                '--seed',
                '7',
                '--output_folder',
                str(out),
            ]
        )
        expected_score = float(REGRESSION_SCORE.read_text().strip())
        got_score = float((out / 'score.txt').read_text().strip())
        assert got_score == pytest.approx(expected_score, rel=1e-9)

    def test_pagerank_flag(self, tmp_path: Path) -> None:
        out = tmp_path / 'ppr_run'
        main(
            [
                '-n',
                str(TEST_PATHWAY),
                '-u',
                str(TEST_UPSTREAM),
                '-d',
                str(TEST_DOWNSTREAM),
                '--pagerank',
                '-p',
                '15',
                '--seed',
                '7',
                '--output_folder',
                str(out),
            ]
        )
        assert (out / 'tiedie.sif').exists()
        assert 'P-value:' in (out / 'report.txt').read_text()

    def test_fixed_alpha_flag_and_zero_permutations(
        self, tmp_path: Path
    ) -> None:
        out = tmp_path / 'alpha_run'
        main(
            [
                '-n',
                str(TEST_PATHWAY),
                '-u',
                str(TEST_UPSTREAM),
                '-d',
                str(TEST_DOWNSTREAM),
                '--alpha',
                '0.09',
                '-p',
                '15',
                '--seed',
                '7',
                '--output_folder',
                str(out),
            ]
        )
        score = float((out / 'score.txt').read_text().strip())
        assert 0.0 <= score <= 1.0
        assert 'P-value:' in (out / 'report.txt').read_text()

        out_p0 = tmp_path / 'p0_run'
        main(
            [
                '-n',
                str(TEST_PATHWAY),
                '-u',
                str(TEST_UPSTREAM),
                '-d',
                str(TEST_DOWNSTREAM),
                '-p',
                '0',
                '--output_folder',
                str(out_p0),
            ]
        )
        assert 'P-value: 1.0' in (out_p0 / 'report.txt').read_text()

    def test_d_expr_flag_end_to_end_and_seed_determinism(
        self, tmp_path: Path
    ) -> None:
        sif = tmp_path / 'net.sif'
        sif.write_text(
            'SRC\t-a>\tTF1\n'
            'TF1\t-t>\tt1\n'
            'TF1\t-t>\tt2\n'
            'TF1\t-t>\tt3\n'
            'TF1\t-t|\te5\n'
            'TF1\t-t|\te6\n'
        )
        up = tmp_path / 'up.input'
        up.write_text('SRC\t10\t+\n')
        out1 = tmp_path / 'd_expr_run1'
        out2 = tmp_path / 'd_expr_run2'

        common = [
            '-n',
            str(sif),
            '-u',
            str(up),
            '--d_expr',
            str(TEST_DE),
            '--min_hub',
            '5',
            '-p',
            '10',
            '--seed',
            '42',
        ]
        main([*common, '--output_folder', str(out1)])
        main([*common, '--output_folder', str(out2)])

        assert (out1 / 'report.txt').exists()
        assert (out1 / 'tiedie.sif').exists()
        assert (out1 / 'report.txt').read_text() == (
            out2 / 'report.txt'
        ).read_text()
        assert (out1 / 'tiedie.sif').read_text() == (
            out2 / 'tiedie.sif'
        ).read_text()

    def test_unmatched_heats_exit_cleanly(self, tmp_path: Path) -> None:
        sif = tmp_path / 'net.sif'
        sif.write_text('A\t-a>\tB\n')
        up = tmp_path / 'up.input'
        up.write_text('NOT_IN_NET\t10\t+\n')
        down = tmp_path / 'down.input'
        down.write_text('B\t10\t+\n')

        with pytest.raises(SystemExit) as excinfo:
            main(
                [
                    '-n',
                    str(sif),
                    '-u',
                    str(up),
                    '-d',
                    str(down),
                    '--output_folder',
                    str(tmp_path / 'out'),
                ]
            )
        assert excinfo.value.code == 1

    def test_slash_in_upstream_node_name_is_sanitized(
        self, tmp_path: Path
    ) -> None:
        out = tmp_path / 'slash_run'
        # Swap up/down so G2/M_arrest is an upstream source node
        main(
            [
                '-n',
                str(TEST_PATHWAY),
                '-u',
                str(TEST_DOWNSTREAM),
                '-d',
                str(TEST_UPSTREAM),
                '-p',
                '5',
                '--seed',
                '1',
                '--output_folder',
                str(out),
            ]
        )
        assert (out / 'G2_M_arrest.cn.sif').exists()

    def test_empty_subnetwork_exits_gracefully(self, tmp_path: Path) -> None:
        # Disconnected edges with very high alpha -> no linking edges between seeds
        sif = tmp_path / 'disc.sif'
        sif.write_text('A\t-a>\tX\nB\t-a>\tY\n')
        up = tmp_path / 'up.input'
        up.write_text('A\t10\t+\n')
        down = tmp_path / 'down.input'
        down.write_text('B\t10\t+\n')
        out = tmp_path / 'empty_run'

        main(
            [
                '-n',
                str(sif),
                '-u',
                str(up),
                '-d',
                str(down),
                '--alpha',
                '99999',
                '-p',
                '5',
                '--output_folder',
                str(out),
            ]
        )
        assert 'No linking subnetwork' in (out / 'report.txt').read_text()

    def test_pcst_flag_reports_clean_error(self, tmp_path: Path) -> None:
        with pytest.raises(SystemExit) as excinfo:
            main(
                [
                    '-n',
                    str(TEST_PATHWAY),
                    '-u',
                    str(TEST_UPSTREAM),
                    '-d',
                    str(TEST_DOWNSTREAM),
                    '--pcst',
                    '--output_folder',
                    str(tmp_path / 'pcst_run'),
                ]
            )
        assert excinfo.value.code == 2

    def test_golden_regression_files_exact_match(self, tmp_path: Path) -> None:
        """Verify all 5 golden files in tests/test_files/REGRESSION/."""
        out = tmp_path / 'golden'
        main(
            [
                '-n',
                str(TEST_PATHWAY),
                '-u',
                str(TEST_UPSTREAM),
                '-d',
                str(TEST_DOWNSTREAM),
                '-k',
                str(TEST_KERNEL),
                '-p',
                '0',
                '--output_folder',
                str(out),
            ]
        )

        # 1. score.txt
        expected_score = float(
            (REGRESSION_DIR / 'score.txt').read_text().strip()
        )
        got_score = float((out / 'score.txt').read_text().strip())
        assert got_score == pytest.approx(expected_score, rel=1e-9)

        # 2 & 3. tiedie.sif and tiedie.cn.sif exact edge sets
        for fname in ('tiedie.sif', 'tiedie.cn.sif'):
            got_edges = {
                line.strip()
                for line in (out / fname).read_text().splitlines()
                if line.strip()
            }
            exp_edges = {
                line.strip()
                for line in (REGRESSION_DIR / fname).read_text().splitlines()
                if line.strip()
            }
            assert got_edges == exp_edges

        # 4. node.stats classifications, out-degrees, and min heats
        def _parse_stats(path: Path) -> dict[str, tuple[str, float, int]]:
            rows = {}
            for line in path.read_text().splitlines()[1:]:
                node, conn, heat, deg = line.split('\t')
                rows[node] = (conn, float(heat), int(deg))
            return rows

        got_stats = _parse_stats(out / 'node.stats')
        exp_stats = _parse_stats(REGRESSION_DIR / 'node.stats')
        assert set(got_stats) == set(exp_stats)
        for node, (exp_conn, exp_heat, exp_deg) in exp_stats.items():
            got_conn, got_heat, got_deg = got_stats[node]
            assert got_conn == exp_conn
            assert got_deg == exp_deg
            assert got_heat == pytest.approx(exp_heat, rel=1e-6, abs=1e-9)

        # 5. heats.NA numerical values
        def _parse_na(path: Path) -> dict[str, float]:
            vals = {}
            for line in path.read_text().splitlines()[1:]:
                k, v = line.split(' = ')
                vals[k] = float(v)
            return vals

        got_heats = _parse_na(out / 'heats.NA')
        exp_heats = _parse_na(REGRESSION_DIR / 'heats.NA')
        assert set(got_heats) == set(exp_heats)
        for node, exp_val in exp_heats.items():
            assert got_heats[node] == pytest.approx(exp_val, rel=1e-6, abs=1e-9)

    def test_extract_subnetwork_parallel_bridges_and_island_rejection(
        self,
    ) -> None:
        """extract_subnetwork keeps parallel bridges and rejects non-bridging islands."""
        net_parallel = {
            'U1': {('-a>', 'L1')},
            'L1': {('-a>', 'M1')},
            'M1': {('-a>', 'D1')},
            'U2': {('-a>', 'L2')},
            'L2': {('-a>', 'D2')},
        }
        up_h = {'U1': 500.0, 'U2': 500.0}
        down_h = {'D1': 500.0, 'D2': 500.0}
        up_d = {
            'U1': 1.0,
            'L1': 0.5,
            'M1': 0.4,
            'D1': 0.2,
            'U2': 1.0,
            'L2': 0.5,
            'D2': 0.2,
        }
        down_d = {
            'U1': 0.2,
            'L1': 0.4,
            'M1': 0.5,
            'D1': 1.0,
            'U2': 0.2,
            'L2': 0.5,
            'D2': 1.0,
        }

        subnet, nodes, _, _ = extract_subnetwork(
            up_h, down_h, up_d, down_d, 1.0, 0.3, net_parallel
        )
        assert nodes == {'U1', 'L1', 'M1', 'D1', 'U2', 'L2', 'D2'}
        assert ('U1', 'L1') in {
            (s, t) for s, es in subnet.items() for _, t in es
        }
        assert ('U2', 'L2') in {
            (s, t) for s, es in subnet.items() for _, t in es
        }

        # Upstream-only cluster + isolated downstream node -> must return (None, None, ...)
        net_island = {'U1': {('-a>', 'U2')}, 'D1': {('-a>', 'D2')}}
        up_i = {'U1': 1000.0}
        down_i = {'D1': 1000.0}
        up_id = {'U1': 0.9, 'U2': 0.1, 'D1': 0.0, 'D2': 0.0}
        down_id = {'U1': 0.0, 'U2': 0.0, 'D1': 0.9, 'D2': 0.1}
        sub_i, nodes_i, _, _ = extract_subnetwork(
            up_i, down_i, up_id, down_id, 1.0, 0.05, net_island
        )
        assert sub_i is None
        assert nodes_i is None
