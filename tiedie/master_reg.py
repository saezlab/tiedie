import numpy as np
from scipy import stats

from .util import parse_heats, classify_interaction


def _bh_fdr(pvals):
    """Apply Benjamini-Hochberg FDR adjustment to a sequence of p-values."""
    n = len(pvals)
    if n == 0:
        return []
    arr = np.asarray(pvals, dtype=np.float64)
    order = np.argsort(arr)
    ranked = arr[order]
    ranks = np.arange(1, n + 1, dtype=np.float64)
    adj = ranked * (n / ranks)
    # Enforce monotonicity from largest to smallest
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = adj
    return out.tolist()


class ActivityScores:
    """Identify transcription factor master regulators via GSEA-style enrichment."""

    def __init__(self, network, scores, min_hub=10, p=1, seed=None):
        """Initialize candidate transcriptional regulators and ranked DE list.

        Args:
            network: Parsed network dict ``{source: set((interaction, target))}``.
            scores: Dict mapping gene names to differential expression scores
                (e.g. SAM d-statistics or t-statistics).
            min_hub: Minimum total transcriptional regulon size required to
                evaluate a candidate regulator (default: ``10``).
            p: Weighting exponent ``p`` applied to ``|score|**p`` in the GSEA
                running sum (default: ``1``).
            seed: Optional RNG seed for reproducible permutation testing.
        """
        self.p = float(p)
        self.rng = np.random.default_rng(seed)
        self.candidates = {}
        self._bg_cache = {}

        # Build ranked DE list first so min_hub filters on measured DE genes
        self.generate_rankings(scores)

        for source, targets in network.items():
            positive_regulon = set()
            negative_regulon = set()
            for interaction, target in targets:
                i_type, mode = classify_interaction(interaction)
                # Only consider transcriptional regulation of measured DE genes
                if mode != 't' or target not in self._gene_set:
                    continue

                if i_type == 1:
                    positive_regulon.add(target)
                elif i_type == -1:
                    negative_regulon.add(target)

            if len(positive_regulon | negative_regulon) >= min_hub:
                self.candidates[source] = (positive_regulon, negative_regulon)

    @staticmethod
    def get_enrichment_score(network, scores, test_set, nperms=1000, seed=None):
        """Calculate enrichment score and two-sided empirical p-value for ``test_set``."""
        mrObj = ActivityScores(network, scores, min_hub=10, seed=seed)

        test_genes = set(test_set)
        score = mrObj.score_reg(test_genes, set())
        eff_size = len(test_genes & mrObj._gene_set)
        bg = mrObj._sample_background_scores(eff_size, 0, nperms)
        pval = ActivityScores.get_pval(score, bg)
        return (score, pval)

    @staticmethod
    def find_regulators(
        network,
        de_file,
        min_hub=10,
        nperms=1000,
        threshold=0.05,
        seed=None,
        fdr=False,
    ):
        """Find significantly active transcriptional master regulators.

        Args:
            network: Parsed directed network dict.
            de_file: Path to differential expression score file.
            min_hub: Minimum regulon size for candidate regulators.
            nperms: Number of random permutations per regulon size.
            threshold: Significance threshold (p-value, or FDR if ``fdr=True``).
            seed: Optional RNG seed for reproducible permutations.
            fdr: If ``True``, apply Benjamini-Hochberg FDR correction.

        Returns:
            Dict mapping significant master regulators to signed heats
            normalized so absolute values sum to ``1000.0``.
        """
        scores, _signs = parse_heats(de_file)
        mrObj = ActivityScores(network, scores, min_hub=min_hub, seed=seed)
        results = mrObj.score_candidates(
            threshold=threshold, nperms=nperms, fdr=fdr
        )
        tfs_heats = {
            tf: float(score_pval[0])
            for tf, score_pval in sorted(
                results.items(), key=lambda item: item[1][0]
            )
            if score_pval[1] <= threshold
        }

        if not tfs_heats:
            raise ValueError('No Significant Regulators Active!')

        t_total = sum(abs(h) for h in tfs_heats.values())
        if t_total == 0.0:
            return dict.fromkeys(tfs_heats, 0.0)

        norm_factor = 1000.0 / t_total
        return {g: h * norm_factor for g, h in tfs_heats.items()}

    @staticmethod
    def get_pval(real, background):
        """Calculate two-sided empirical p-value from a null distribution."""
        if len(background) == 0:
            return 1.0
        bg = np.asarray(background, dtype=np.float64)
        count = int(np.count_nonzero(np.abs(bg) >= abs(float(real))))
        return float((count + 1.0) / (bg.size + 1.0))

    def score_candidates(self, threshold=0.05, nperms=1000, fdr=False):
        """Score all candidate regulators with permutation testing.

        Args:
            threshold: Significance threshold for retaining candidates.
            nperms: Number of permutations for background distribution.
            fdr: If ``True``, adjust p-values with Benjamini-Hochberg FDR
                before thresholding.

        Returns:
            Dict mapping significant candidate names to ``(enrichment_score, pval)``.
        """
        raw_results = []
        for candidate, (pos, neg) in self.candidates.items():
            score = self.score_reg(pos, neg)
            bg = self.generate_background(candidate, nperms)
            pval = ActivityScores.get_pval(score, bg)
            raw_results.append((candidate, score, pval))

        if not raw_results:
            return {}

        if fdr:
            adj_pvals = _bh_fdr([p for _c, _s, p in raw_results])
            effective = [
                (c, s, adj_p)
                for (c, s, _p), adj_p in zip(
                    raw_results, adj_pvals, strict=True
                )
            ]
        else:
            effective = raw_results

        return {c: (s, p) for c, s, p in effective if p <= threshold}

    def _sample_background_scores(self, n_pos, n_neg, nperms, n_both=0):
        """Vectorized O(P * k log k) GSEA null distribution with caching.

        Handles disjoint positive-only (``n_pos``), negative-only (``n_neg``),
        and dual-sign (``n_both``) regulon targets consistently with ``score_reg``.
        """
        n_genes = len(self.gene_list)
        nperms = int(nperms)
        if nperms <= 0 or n_genes == 0:
            return []

        n_both = min(int(n_both), n_genes)
        n_pos = min(int(n_pos), n_genes - n_both)
        n_neg = min(int(n_neg), n_genes - n_both - n_pos)
        n_unique = n_pos + n_neg + n_both
        k = n_pos + n_neg + 2 * n_both
        L = self._list_len
        n_miss = L - k
        if k == 0 or n_miss <= 0:
            return [0.0] * nperms

        cache_key = (n_pos, n_neg, n_both, nperms)
        if cache_key in self._bg_cache:
            return self._bg_cache[cache_key]

        # Sample n_unique distinct genes per permutation without replacement
        if n_genes <= 4096 and n_unique > 1:
            keys = self.rng.random((nperms, n_genes))
            sampled = np.argpartition(keys, n_unique - 1, axis=1)[:, :n_unique]
        elif n_unique == 1:
            sampled = self.rng.integers(0, n_genes, size=(nperms, 1))
        else:
            sampled = np.empty((nperms, n_unique), dtype=np.int32)
            for j in range(nperms):
                sampled[j] = self.rng.choice(
                    n_genes, size=n_unique, replace=False
                )

        hits = np.empty((nperms, k), dtype=np.int32)
        col = 0
        if n_pos > 0:
            hits[:, col : col + n_pos] = self._pos_idx_arr[sampled[:, :n_pos]]
            col += n_pos
        if n_neg > 0:
            hits[:, col : col + n_neg] = self._neg_idx_arr[
                sampled[:, n_pos : n_pos + n_neg]
            ]
            col += n_neg
        if n_both > 0:
            dual_genes = sampled[:, n_pos + n_neg :]
            hits[:, col : col + n_both] = self._pos_idx_arr[dual_genes]
            col += n_both
            hits[:, col : col + n_both] = self._neg_idx_arr[dual_genes]

        hits.sort(axis=1)
        weights = self._abs_weights[hits]
        norm = weights.sum(axis=1, keepdims=True)
        zero_norm = norm[:, 0] == 0.0
        safe_norm = np.where(norm > 0.0, norm, 1.0)

        w_norm = weights / safe_norm
        cum_after = np.cumsum(w_norm, axis=1)
        misses_before = hits - np.arange(k, dtype=np.int32)[None, :]
        miss_penalty = misses_before / float(n_miss)

        rs_after = cum_after - miss_penalty
        rs_before = rs_after - w_norm

        max_rs = np.maximum(0.0, rs_after.max(axis=1))
        min_rs = np.minimum(0.0, rs_before.min(axis=1))
        es = max_rs + min_rs
        if np.any(zero_norm):
            es[zero_norm] = 0.0

        result = es.tolist()
        self._bg_cache[cache_key] = result
        return result

    def generate_background(self, candidate, nperms):
        """Generate background enrichment score distribution for ``candidate``."""
        pos, neg = self.candidates[candidate]
        de_genes = self._gene_set
        pos_de = pos & de_genes
        neg_de = neg & de_genes
        both = pos_de & neg_de
        return self._sample_background_scores(
            len(pos_de - both),
            len(neg_de - both),
            nperms,
            n_both=len(both),
        )

    def generate_rankings(self, scores):
        """Build combined ``+/-`` differential expression ranking ``R_c``.

        Uses palindromic mirror tie-breaking (1-indexed gene rank ``r`` with
        key ``(-val, -r)`` for ``'+'`` and ``(+val, +r)`` for ``'-'``) so
        ``R_c[2N - 1 - i]`` is guaranteed to be the exact sign mirror of
        ``R_c[i]`` even on tied or zero DE scores.

        Args:
            scores: Dict mapping gene names to numeric DE scores.
        """
        self.raw_scores = {g: float(s) for g, s in scores.items()}
        self.pos_de_set = {g for g, s in self.raw_scores.items() if s > 0.0}
        self.neg_de_set = {g for g, s in self.raw_scores.items() if s < 0.0}

        sorted_genes = sorted(
            self.raw_scores.items(), key=lambda kv: (-kv[1], kv[0])
        )
        self.gene_list = [g for g, _s in sorted_genes]
        self._gene_set = set(self.gene_list)

        # 1-indexed deterministic gene rank ensures key(g, '-') == -key(g, '+') strictly
        gene_rank = {
            g: idx + 1 for idx, g in enumerate(sorted(self.raw_scores))
        }
        entries = []
        for gene, val in self.raw_scores.items():
            rank = gene_rank[gene]
            entries.append((-val, -rank, gene, '+', val))
            entries.append((val, rank, gene, '-', -val))

        entries.sort(key=lambda item: (item[0], item[1]))

        self.scores = [item[4] for item in entries]
        self.list = [(item[2], item[3]) for item in entries]
        self._list_len = len(self.list)

        self._pos_index = {}
        self._neg_index = {}
        for idx, (gene, sign) in enumerate(self.list):
            if sign == '+':
                self._pos_index[gene] = idx
            else:
                self._neg_index[gene] = idx

        self._pos_idx_arr = np.fromiter(
            (self._pos_index[g] for g in self.gene_list),
            dtype=np.int32,
            count=len(self.gene_list),
        )
        self._neg_idx_arr = np.fromiter(
            (self._neg_index[g] for g in self.gene_list),
            dtype=np.int32,
            count=len(self.gene_list),
        )
        self._abs_weights = (
            np.abs(np.asarray(self.scores, dtype=np.float64)) ** self.p
        )
        self._bg_cache.clear()

    def score_chisq(self, pos_query_set, neg_query_set):
        """Test association between regulon sign and DE direction via Fisher's exact test.

        Args:
            pos_query_set: Set of positively regulated target genes.
            neg_query_set: Set of negatively regulated target genes.

        Returns:
            Two-sided p-value in ``[0, 1]``.
        """
        pos_set = set(pos_query_set)
        neg_set = set(neg_query_set)

        up_agree = len(pos_set & self.pos_de_set)
        up_disagree = len(pos_set & self.neg_de_set)
        down_disagree = len(neg_set & self.pos_de_set)
        down_agree = len(neg_set & self.neg_de_set)

        if (up_agree + up_disagree) > 0 and (down_agree + down_disagree) > 0:
            table = np.array(
                [[up_agree, up_disagree], [down_disagree, down_agree]],
                dtype=np.int64,
            )
            _, pval = stats.fisher_exact(table)
            return float(pval)

        # Single-sided regulon fallback: compare query set vs remaining DE genes
        if (up_agree + up_disagree) > 0:
            bg_pos = len(self.pos_de_set - pos_set)
            bg_neg = len(self.neg_de_set - pos_set)
            table = np.array(
                [[up_agree, up_disagree], [bg_pos, bg_neg]], dtype=np.int64
            )
            _, pval = stats.fisher_exact(table)
            return float(pval)

        if (down_agree + down_disagree) > 0:
            bg_pos = len(self.pos_de_set - neg_set)
            bg_neg = len(self.neg_de_set - neg_set)
            table = np.array(
                [[down_disagree, down_agree], [bg_pos, bg_neg]],
                dtype=np.int64,
            )
            _, pval = stats.fisher_exact(table)
            return float(pval)

        return 1.0

    def score_reg(self, pos_query_set, neg_query_set):
        """Compute exact GSEA enrichment score in O(k log k) (Lim et al., 2009 PSB).

        Hits are weighted by ``|score|**p`` and normalized to sum to ``1.0``;
        misses decrement by ``1 / (len(R_c) - n_hits)`` so the walk always
        starts and ends at ``0.0`` and ``ES`` lies strictly in ``[-1, 1]``.
        """
        pos_set = set(pos_query_set)
        neg_set = set(neg_query_set)
        hit_indices = [
            self._pos_index[g] for g in pos_set if g in self._pos_index
        ]
        hit_indices.extend(
            self._neg_index[g] for g in neg_set if g in self._neg_index
        )

        k = len(hit_indices)
        n_miss = self._list_len - k
        if k == 0 or n_miss <= 0:
            return 0.0

        hits = np.asarray(hit_indices, dtype=np.int32)
        hits.sort()

        weights = self._abs_weights[hits]
        sum_norm_const = float(weights.sum())
        if sum_norm_const == 0.0:
            return 0.0

        w_norm = weights / sum_norm_const
        cum_after = np.cumsum(w_norm)
        misses_before = hits - np.arange(k, dtype=np.int32)
        miss_penalty = misses_before / float(n_miss)

        rs_after = cum_after - miss_penalty
        rs_before = rs_after - w_norm

        max_rs = max(0.0, float(rs_after.max()))
        min_rs = min(0.0, float(rs_before.min()))
        return max_rs + min_rs
