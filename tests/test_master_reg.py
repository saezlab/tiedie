"""Tests for ActivityScores master regulator GSEA analysis."""

from pathlib import Path

from scipy import stats
import pytest

from tiedie.util import parse_net, parse_heats
from tiedie.master_reg import ActivityScores, _bh_fdr


TEST_DIR = Path(__file__).parent / 'test_files'
TEST_DE = TEST_DIR / 'de.input'
TEST_PATHWAY = TEST_DIR / 'test.pathway.sif'


def _naive_gsea(mr: ActivityScores, pos: set[str], neg: set[str]) -> float:
    """Reference O(2N) full-walk GSEA implementation."""
    L = len(mr.list)
    is_hit = [
        (s == '+' and g in pos) or (s == '-' and g in neg) for g, s in mr.list
    ]
    n_hits = sum(is_hit)
    n_miss = L - n_hits
    if n_hits == 0 or n_miss <= 0:
        return 0.0
    weights = [
        (abs(sc) ** mr.p) if h else 0.0
        for sc, h in zip(mr.scores, is_hit, strict=True)
    ]
    nr = sum(weights)
    if nr == 0.0:
        return 0.0
    rs = 0.0
    mx = 0.0
    mn = 0.0
    for h, w in zip(is_hit, weights, strict=True):
        rs += (w / nr) if h else (-1.0 / n_miss)
        mx = max(mx, rs)
        mn = min(mn, rs)
    assert abs(rs) < 1e-12
    return mx + mn


class TestActivityScores:
    """Tests for GSEA running sum, null sampling, p-values, and Fisher's exact test."""

    def test_score_reg_matches_naive_and_bounds(self) -> None:
        de, _ = parse_heats(str(TEST_DE))
        net = parse_net(str(TEST_PATHWAY))

        for p in (0, 1, 2):
            mr = ActivityScores(net, de, min_hub=3, p=p, seed=42)
            # Tie-free regulon verifies exact inversion symmetry
            pos = {'t2', 'e1', 'j3'}
            neg = {'t6', 'e4', 'e5'}

            es = mr.score_reg(pos, neg)
            es_inv = mr.score_reg(neg, pos)
            assert -1.0 <= es <= 1.0
            assert -1.0 <= es_inv <= 1.0
            assert es == pytest.approx(_naive_gsea(mr, pos, neg), abs=1e-12)
            assert es_inv == pytest.approx(-es, abs=1e-12)

    def test_zero_weight_and_empty_regulons_return_zero(self) -> None:
        de = {'g1': 0.0, 'g2': 0.0, 'g3': 5.0, 'g4': -5.0}
        mr = ActivityScores({}, de, min_hub=1, p=1, seed=0)
        assert mr.score_reg({'g1', 'g2'}, set()) == 0.0
        assert mr.score_reg(set(), set()) == 0.0
        assert mr.score_reg({'MISSING'}, set()) == 0.0

    def test_find_regulators_respects_nperms_and_threshold(
        self, tmp_path: Path
    ) -> None:
        net = {
            'TF_ACTIVE': {
                ('-t>', 't1'),
                ('-t>', 't2'),
                ('-t>', 't3'),
                ('-t|', 'e5'),
                ('-t|', 'e6'),
            },
            'TF_NOISE': {
                ('-t>', 'e3'),
                ('-t>', 't4'),
                ('-t>', 'j2'),
                ('-t|', 'e2'),
                ('-t|', 'j3'),
            },
        }
        regs = ActivityScores.find_regulators(
            net, str(TEST_DE), min_hub=5, nperms=200, threshold=0.05, seed=7
        )
        assert 'TF_ACTIVE' in regs
        assert regs['TF_ACTIVE'] > 0
        assert sum(abs(v) for v in regs.values()) == pytest.approx(1000.0)

        # Verify score_candidates honors nperms explicitly
        de, _ = parse_heats(str(TEST_DE))
        mr = ActivityScores(net, de, min_hub=5, seed=7)
        bg = mr.generate_background('TF_ACTIVE', 77)
        assert len(bg) == 77

    def test_oversized_regulon_and_get_enrichment_score_py311_safe(
        self,
    ) -> None:
        de = {'g1': 5.0, 'g2': 3.0, 'g3': -2.0, 'g4': -4.0}
        net = {
            'TF1': {
                ('-t>', 'g1'),
                ('-t>', 'g2'),
                ('-t>', 'g3'),
                ('-t|', 'g2'),
                ('-t|', 'g4'),
                ('-t>', 'NOT_IN_DE'),
            }
        }
        mr = ActivityScores(net, de, min_hub=1, seed=3)
        bg = mr.generate_background('TF1', 20)
        assert len(bg) == 20

        es, pval = ActivityScores.get_enrichment_score(
            net, de, {'g1', 'g2'}, nperms=20, seed=3
        )
        assert -1.0 <= es <= 1.0
        assert 0.0 < pval <= 1.0

    def test_two_sided_pval_and_score_chisq(self) -> None:
        bg = [-0.9, -0.5, 0.1, 0.2, 0.8]
        # |real|=0.85 -> only |-0.9| >= 0.85 -> (1 + 1) / (5 + 1) = 1/3
        assert ActivityScores.get_pval(0.85, bg) == pytest.approx(2.0 / 6.0)
        assert ActivityScores.get_pval(-0.85, bg) == pytest.approx(2.0 / 6.0)

        de, _ = parse_heats(str(TEST_DE))
        mr = ActivityScores({}, de, min_hub=1)
        p_strong = mr.score_chisq(
            {'t1', 't2', 't3', 'e1'}, {'t5', 't6', 'e5', 'e6'}
        )
        assert 0.0 <= p_strong < 0.05
        assert mr.score_chisq(set(), set()) == 1.0

    def test_get_enrichment_score_uses_effective_de_size(self) -> None:
        """Missing genes in test_set must not inflate null regulon size."""
        de, _ = parse_heats(str(TEST_DE))
        s1, p1 = ActivityScores.get_enrichment_score(
            {}, de, {'t1', 't2'}, nperms=200, seed=123
        )
        s2, p2 = ActivityScores.get_enrichment_score(
            {},
            de,
            {'t1', 't2', 'MISSING1', 'MISSING2', 'MISSING3', 'MISSING4'},
            nperms=200,
            seed=123,
        )
        assert s1 == pytest.approx(s2)
        assert p1 == pytest.approx(p2)

    def test_score_reg_deduplicates_list_inputs(self) -> None:
        de, _ = parse_heats(str(TEST_DE))
        mr = ActivityScores({}, de, min_hub=1)
        es_set = mr.score_reg({'t1', 't2'}, {'e5', 'e6'})
        es_dup = mr.score_reg(['t1', 't1', 't2'], ['e5', 'e6', 'e6'])
        assert es_dup == pytest.approx(es_set, abs=1e-12)

    def test_inversion_antisymmetry_holds_on_tied_and_zero_de_scores(
        self,
    ) -> None:
        """Palindromic mirror tie-breaking guarantees ES(pos, neg) == -ES(neg, pos) for all p."""
        de = {
            'gA': 0.0,
            'gB': 0.0,
            'gC': 5.0,
            'gD': -5.0,
            'gE': 3.0,
            'gF': -3.0,
        }
        for p in (0, 1, 2):
            mr = ActivityScores({}, de, min_hub=1, p=p)
            for pos, neg in [
                ({'gA'}, set()),
                ({'gC', 'gE'}, {'gD'}),
                ({'gA', 'gC'}, {'gB', 'gF'}),
            ]:
                es = mr.score_reg(pos, neg)
                es_inv = mr.score_reg(neg, pos)
                assert es + es_inv == pytest.approx(0.0, abs=1e-12)

    def test_min_hub_filters_on_measured_de_genes_and_handles_dual_sign(
        self,
    ) -> None:
        """min_hub counts only measured DE genes; dual-sign targets match null."""
        de = {'g1': 5.0, 'g2': 3.0, 'g3': -2.0, 'g4': -4.0}
        # 20 network targets, only 2 measured in DE -> excluded at min_hub=10
        unmeasured_edges = {('-t>', 'g1'), ('-t>', 'g2')} | {
            ('-t>', f'UNMEASURED_{i}') for i in range(18)
        }
        net = {
            'TF_UNMEASURED': unmeasured_edges,
            'TF_DUAL': {
                ('-t>', 'g1'),
                ('-t>', 'g2'),
                ('-t|', 'g2'),
                ('-t|', 'g4'),
            },
        }
        mr10 = ActivityScores(net, de, min_hub=10, seed=7)
        assert 'TF_UNMEASURED' not in mr10.candidates

        mr2 = ActivityScores(net, de, min_hub=2, seed=7)
        assert 'TF_DUAL' in mr2.candidates
        bg = mr2.generate_background('TF_DUAL', 25)
        assert len(bg) == 25
        assert all(-1.0 <= v <= 1.0 for v in bg)

    def test_bh_fdr_matches_scipy_and_single_sided_score_chisq(self) -> None:
        """_bh_fdr matches scipy.stats.false_discovery_control; single-sided Fisher exact."""
        assert _bh_fdr([]) == []
        for pvals in (
            [0.0, 0.01, 0.04, 0.04, 0.5, 1.0],
            [0.2, 0.001, 0.05, 0.03],
            [0.5],
        ):
            expected = stats.false_discovery_control(pvals, method='bh')
            assert _bh_fdr(pvals) == pytest.approx(expected, rel=1e-12)

        # Exercise fdr=True in score_candidates
        de, _ = parse_heats(str(TEST_DE))
        net = {
            'TF_ACTIVE': {
                ('-t>', 't1'),
                ('-t>', 't2'),
                ('-t>', 't3'),
                ('-t|', 'e5'),
                ('-t|', 'e6'),
            },
            'TF_NOISE': {
                ('-t>', 'e3'),
                ('-t>', 't4'),
                ('-t>', 'j2'),
                ('-t|', 'e2'),
                ('-t|', 'j3'),
            },
        }
        mr = ActivityScores(net, de, min_hub=5, seed=7)
        res_fdr = mr.score_candidates(threshold=0.05, nperms=200, fdr=True)
        assert 'TF_ACTIVE' in res_fdr
        assert 'TF_NOISE' not in res_fdr

        # Single-sided positive-only and negative-only score_chisq branches
        pos_q = {'t1', 't2', 't3', 'e1'}
        p_pos = mr.score_chisq(pos_q, set())
        _, ref_pos = stats.fisher_exact(
            [
                [len(pos_q & mr.pos_de_set), len(pos_q & mr.neg_de_set)],
                [
                    len(mr.pos_de_set - pos_q),
                    len(mr.neg_de_set - pos_q),
                ],
            ]
        )
        assert p_pos == pytest.approx(ref_pos, rel=1e-12)

        neg_q = {'t5', 't6', 'e5', 'e6'}
        p_neg = mr.score_chisq(set(), neg_q)
        _, ref_neg = stats.fisher_exact(
            [
                [len(neg_q & mr.pos_de_set), len(neg_q & mr.neg_de_set)],
                [
                    len(mr.pos_de_set - neg_q),
                    len(mr.neg_de_set - neg_q),
                ],
            ]
        )
        assert p_neg == pytest.approx(ref_neg, rel=1e-12)
