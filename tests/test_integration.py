"""Integration tests for TieDIE using GBM example data."""

from pathlib import Path

import numpy as np
import networkx as nx

from tiedie import ScipyKernel
from tiedie.cli import main
from tiedie.util import (
    parse_net,
    parse_heats,
    normalize_heats,
    get_network_nodes,
)


TEST_DIR = Path(__file__).parent / 'test_files'
GBM_PATHWAY = TEST_DIR / 'gbm_pathway.sif'
GBM_UPSTREAM = TEST_DIR / 'gbm_upstream.input'
GBM_DOWNSTREAM = TEST_DIR / 'gbm_downstream.input'


class TestGBMExample:
    """Integration tests using the GBM (Glioblastoma) example data."""

    def test_parse_network(self) -> None:
        """Test parsing the GBM pathway network."""
        network = parse_net(str(GBM_PATHWAY))

        assert len(network) > 0
        # Check that known nodes are present
        nodes = get_network_nodes(network)
        assert 'PIK3CA' in nodes
        assert 'PTEN' in nodes
        assert 'AKT1' in nodes

    def test_parse_heats(self) -> None:
        """Test parsing upstream and downstream heat inputs."""
        upstream_heats, upstream_signs = parse_heats(str(GBM_UPSTREAM))
        downstream_heats, downstream_signs = parse_heats(str(GBM_DOWNSTREAM))

        assert len(upstream_heats) > 0
        assert len(downstream_heats) > 0
        assert 'PIK3R1' in upstream_heats
        assert 'PTEN' in upstream_heats
        assert 'G2/M_arrest' in downstream_heats

    def test_diffuse_heats(self) -> None:
        """Test heat diffusion on the GBM network."""
        upstream_heats, _ = parse_heats(str(GBM_UPSTREAM))

        # Normalize heats
        normalized = normalize_heats(upstream_heats)

        # Create kernel and diffuse
        diffuser = ScipyKernel(str(GBM_PATHWAY))
        diffused = diffuser.diffuse(normalized, reverse=False)

        # Check that diffusion produces non-zero heats
        assert len(diffused) > 0
        assert any(v > 0 for v in diffused.values())

        # Nodes with initial heat should have higher diffused values
        for node in normalized:
            if normalized[node] > 0 and node in diffused:
                assert diffused[node] > 0

    def test_bidirectional_diffusion(self) -> None:
        """Test that bidirectional diffusion produces connecting nodes."""
        upstream_heats, _ = parse_heats(str(GBM_UPSTREAM))
        downstream_heats, _ = parse_heats(str(GBM_DOWNSTREAM))

        # Normalize heats
        upstream_norm = normalize_heats(upstream_heats)
        downstream_norm = normalize_heats(downstream_heats)

        # Create kernel
        diffuser = ScipyKernel(str(GBM_PATHWAY))

        # Diffuse from upstream (forward)
        up_diffused = diffuser.diffuse(upstream_norm, reverse=False)

        # Diffuse from downstream (reverse)
        down_diffused = diffuser.diffuse(downstream_norm, reverse=True)

        # Check that both directions produce results
        assert len(up_diffused) > 0
        assert len(down_diffused) > 0

        # Find nodes with heat from both directions (potential linkers)
        linker_candidates = set(up_diffused.keys()) & set(down_diffused.keys())
        assert len(linker_candidates) > 0

    def test_gbm_full_cli_end_to_end(self, tmp_path: Path) -> None:
        """Full CLI run on GBM pathway yields non-empty bridging subnetwork & causal paths."""
        out = tmp_path / 'gbm_out'
        main(
            [
                '-n',
                str(GBM_PATHWAY),
                '-u',
                str(GBM_UPSTREAM),
                '-d',
                str(GBM_DOWNSTREAM),
                '-p',
                '30',
                '--seed',
                '42',
                '--output_folder',
                str(out),
            ]
        )
        sif_lines = [
            line.strip()
            for line in (out / 'tiedie.sif').read_text().splitlines()
            if line.strip()
        ]
        cn_lines = [
            line.strip()
            for line in (out / 'tiedie.cn.sif').read_text().splitlines()
            if line.strip()
        ]
        assert len(sif_lines) > 0
        assert len(cn_lines) > 0
        assert 'P-value:' in (out / 'report.txt').read_text()


class TestPlantedPathwayRecovery:
    """End-to-end ground-truth recovery benchmark on a synthetic ~150-node network."""

    def test_recovers_planted_cascade_and_rejects_decoys(
        self, tmp_path: Path
    ) -> None:
        """Both ScipyKernel and --pagerank, with -d and --d_expr, recover S->L1->L2->TF."""
        rng = np.random.default_rng(2026)
        # 220-node background scale-free graph with bystander hubs
        n_bg = 220
        G = nx.barabasi_albert_graph(n_bg, 2, seed=2026)
        edges = []
        for u, v in G.edges():
            if rng.random() < 0.5:
                edges.append((f'BG{u}', '-a>', f'BG{v}'))
            else:
                edges.append((f'BG{v}', '-a>', f'BG{u}'))

        # Planted cohesive sign-consistent cascade module:
        # S1..S4 (+) -> L1, L3 -> L2, L4 -> TF_MASTER (+)
        planted_edges = [
            ('S1', '-a>', 'L1'),
            ('S2', '-a>', 'L1'),
            ('S3', '-a>', 'L3'),
            ('S4', '-a>', 'L3'),
            ('S1', '-a>', 'L3'),
            ('L1', '-a>', 'L2'),
            ('L3', '-a>', 'L2'),
            ('L1', '-a>', 'L4'),
            ('L3', '-a>', 'L4'),
            ('L2', '-a>', 'TF_MASTER'),
            ('L4', '-a>', 'TF_MASTER'),
        ]
        # Sign-inconsistent decoy: S1(+) -a| DECOY -a> TF_MASTER(+) (arrives as -1)
        decoy_edges = [
            ('S1', '-a|', 'DECOY'),
            ('DECOY', '-a>', 'TF_MASTER'),
        ]
        # Attach planted cascade to peripheral background signaling nodes
        # so upstream sources have realistic signaling degrees (>=2)
        bridge_bg = [
            ('S1', '-a>', 'BG120'),
            ('S2', '-a>', 'BG135'),
            ('S3', '-a>', 'BG150'),
            ('S4', '-a>', 'BG165'),
            ('TF_MASTER', '-a>', 'BG180'),
        ]
        # Transcriptional regulon for TF_MASTER (10 targets: 5 up, 5 down)
        tf_targets_pos = [f'TG_UP_{i}' for i in range(5)]
        tf_targets_neg = [f'TG_DN_{i}' for i in range(5)]
        regulon_edges = [('TF_MASTER', '-t>', g) for g in tf_targets_pos] + [
            ('TF_MASTER', '-t|', g) for g in tf_targets_neg
        ]

        # Distractor TF with 10 random unperturbed targets
        noise_tf_edges = [('TF_NOISE', '-t>', f'BG{10 + i}') for i in range(10)]

        sif_path = tmp_path / 'planted.sif'
        all_edges = (
            edges
            + planted_edges
            + decoy_edges
            + bridge_bg
            + regulon_edges
            + noise_tf_edges
        )
        sif_path.write_text(
            '\n'.join(f'{s}\t{rel}\t{t}' for s, rel, t in all_edges) + '\n'
        )

        up_path = tmp_path / 'up.input'
        up_path.write_text('S1\t25\t+\nS2\t25\t+\nS3\t25\t+\nS4\t25\t+\n')

        down_path = tmp_path / 'down.input'
        down_path.write_text('TF_MASTER\t100\t+\n')

        # DE scores: strong signal on TF_MASTER regulon, Gaussian noise on background
        de_lines = []
        for g in tf_targets_pos:
            de_lines.append(f'{g}\t{8.0 + float(rng.random()):.4f}')
        for g in tf_targets_neg:
            de_lines.append(f'{g}\t{-8.0 - float(rng.random()):.4f}')
        for i in range(n_bg):
            de_lines.append(f'BG{i}\t{float(rng.normal(0.0, 1.0)):.4f}')
        de_path = tmp_path / 'de.input'
        de_path.write_text('\n'.join(de_lines) + '\n')

        configs = [
            ('heat_down', ['-d', str(down_path)]),
            ('ppr_down', ['-d', str(down_path), '--pagerank']),
            ('heat_dexpr', ['--d_expr', str(de_path), '--min_hub', '8']),
            (
                'ppr_dexpr',
                ['--d_expr', str(de_path), '--min_hub', '8', '--pagerank'],
            ),
        ]

        for label, extra_args in configs:
            out = tmp_path / f'out_{label}'
            main(
                [
                    '-n',
                    str(sif_path),
                    '-u',
                    str(up_path),
                    *extra_args,
                    '-s',
                    '0.75',
                    '-c',
                    '4',
                    '-p',
                    '100',
                    '--seed',
                    '42',
                    '--output_folder',
                    str(out),
                ]
            )

            cn_edges = {
                tuple(line.strip().split('\t'))
                for line in (out / 'tiedie.cn.sif').read_text().splitlines()
                if line.strip()
            }
            # Planted linkers L1 -> L2 -> TF_MASTER must be recovered
            assert ('L1', '-a>', 'L2') in cn_edges, f'{label}: missing L1->L2'
            assert (
                'L2',
                '-a>',
                'TF_MASTER',
            ) in cn_edges, f'{label}: missing L2->TF'
            # Sign-inconsistent DECOY must be excluded
            assert all('DECOY' not in (s, t) for s, _, t in cn_edges), (
                f'{label}: leaked DECOY into causal paths'
            )

            # Empirical p-value must be statistically significant (< 0.05)
            report = (out / 'report.txt').read_text()
            pval_line = next(
                line
                for line in report.splitlines()
                if line.startswith('P-value:')
            )
            pval = float(pval_line.split()[1])
            assert pval < 0.05, f'{label}: expected p < 0.05, got {pval}'
