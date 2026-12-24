"""Tests for interaction classification and causal path DFS."""

from tiedie.cli import find_consistent_paths
from tiedie.util import (
    is_rewired,
    search_dfs,
    classify_state,
    classify_interaction,
    compute_backward_distances,
)


class TestInteractionClassification:
    """Tests for classify_interaction and is_rewired."""

    def test_standard_and_multichar_interactions(self) -> None:
        assert classify_interaction('-component>') == (0, 'component')
        assert classify_interaction('component>') == (0, 'component')
        assert classify_interaction('-a>') == (1, 'a')
        assert classify_interaction('-t>') == (1, 't')
        assert classify_interaction('-a|') == (-1, 'a')
        assert classify_interaction('-t|') == (-1, 't')
        # Multi-character inhibition labels must NOT be flipped to activation
        assert classify_interaction('inhibits|') == (-1, 'inhibits')
        assert classify_interaction('-inh|') == (-1, 'inh')
        assert classify_interaction('activates>') == (1, 'activates')
        assert classify_interaction('-REWIRED>') == (1, 'REWIRED')
        assert classify_interaction('-REWIRED|') == (-1, 'REWIRED')

    def test_is_rewired_does_not_flag_component(self) -> None:
        assert is_rewired('-component>') is False
        assert is_rewired('component>') is False
        assert is_rewired('-a>') is False
        assert is_rewired('-REWIRED>') is True
        assert is_rewired('-REWIRED|') is True


class TestCausalSearchDFS:
    """Tests for cycle-free, sign-consistent, pruned search_dfs."""

    def test_cycle_detection_terminates_without_inflating_paths(self) -> None:
        # Cycle A <-> B leading to target T
        net = {
            'A': {('-a>', 'B')},
            'B': {('-a>', 'A'), ('-a>', 'T')},
            'T': {('-a>', 'A')},
        }
        gene_states, t_states = classify_state({'A': '+'}, {'T': '+'})
        discovered = set()
        true_paths = []
        false_paths = []
        bwd = compute_backward_distances(net, {'T'}, max_depth=6)

        search_dfs(
            'A',
            1,
            discovered,
            set(),
            {'T'},
            net,
            gene_states,
            t_states,
            6,
            true_paths,
            false_paths,
            False,
            visited={'A'},
            bwd_dist=bwd,
        )

        # Only one simple path A -> B -> T exists (no looping A->B->A->B->T)
        assert true_paths == ['T']
        assert false_paths == []
        assert discovered == {('A', '-a>', 'B'), ('B', '-a>', 'T')}

    def test_overlapping_up_down_node_uses_downstream_sign(self) -> None:
        # Node X is upstream '+' AND downstream '-' (via inhibiting path A -a| X)
        net = {'A': {('-a|', 'X')}}
        gene_states, t_states = classify_state({'A': '+', 'X': '+'}, {'X': '-'})
        discovered = set()
        true_paths = []
        false_paths = []

        search_dfs(
            'A',
            1,
            discovered,
            set(),
            {'X'},
            net,
            gene_states,
            t_states,
            3,
            true_paths,
            false_paths,
            False,
        )

        assert true_paths == ['X']
        assert discovered == {('A', '-a|', 'X')}

    def test_backward_pruning_matches_unpruned_dfs_exactly(self) -> None:
        net = {
            'S': {('-a>', 'M1'), ('-a>', 'DEAD1')},
            'DEAD1': {('-a>', 'DEAD2')},
            'DEAD2': {('-a>', 'DEAD3')},
            'M1': {('-a|', 'T1'), ('-a>', 'T2')},
            'T1': {('-a>', 'T2')},
        }
        gene_states, t_states = classify_state(
            {'S': '+'}, {'T1': '-', 'T2': '+'}
        )

        disc_unpruned, tp_unpruned, fp_unpruned = set(), [], []
        search_dfs(
            'S',
            1,
            disc_unpruned,
            set(),
            {'T1', 'T2'},
            net,
            gene_states,
            t_states,
            3,
            tp_unpruned,
            fp_unpruned,
            False,
        )

        bwd = compute_backward_distances(net, {'T1', 'T2'}, 3)
        disc_pruned, tp_pruned, fp_pruned = set(), [], []
        search_dfs(
            'S',
            1,
            disc_pruned,
            set(),
            {'T1', 'T2'},
            net,
            gene_states,
            t_states,
            3,
            tp_pruned,
            fp_pruned,
            False,
            visited={'S'},
            bwd_dist=bwd,
        )

        assert disc_pruned == disc_unpruned
        assert sorted(tp_pruned) == sorted(tp_unpruned)
        assert sorted(fp_pruned) == sorted(fp_unpruned)

    def test_sign_aware_pruning_and_blocks_contradicted_intermediate_target(
        self,
    ) -> None:
        """Contradicted observed target T1 must not pass wrong sign onward to T2."""
        # S (+) -a> T1 (observed -) -a> T2 (observed +) -> contradicted at T1!
        # S (+) -a> M -a> T2 (observed +) -> valid consistent path
        net = {
            'S': {('-a>', 'T1'), ('-a>', 'M')},
            'T1': {('-a>', 'T2')},
            'M': {('-a>', 'T2')},
        }
        gene_states, t_states = classify_state(
            {'S': '+'}, {'T1': '-', 'T2': '+'}
        )
        bwd = compute_backward_distances(
            net, {'T1', 'T2'}, max_depth=3, target_signs=t_states
        )
        discovered, tp, fp = set(), [], []
        search_dfs(
            'S',
            1,
            discovered,
            set(),
            {'T1', 'T2'},
            net,
            gene_states,
            t_states,
            3,
            tp,
            fp,
            False,
            visited={'S'},
            bwd_dist=bwd,
        )
        assert discovered == {('S', '-a>', 'M'), ('M', '-a>', 'T2')}
        assert tp == ['T2']
        assert fp == []

    def test_component_complex_traversal_preserves_sign(self) -> None:
        """-component> edges traverse protein complexes with neutral (+1) sign."""
        # S1 (+) -component> COMP1 -a> T1 (+) -> consistent
        # S2 (-) -component> COMP2 -a| T2 (+) -> consistent (-1 * +1 * -1 = +1)
        net = {
            'S1': {('-component>', 'COMP1')},
            'COMP1': {('-a>', 'T1')},
            'S2': {('-component>', 'COMP2')},
            'COMP2': {('-a|', 'T2')},
        }
        tp, fp, validated = find_consistent_paths(
            {'S1': '+', 'S2': '-'},
            {'T1': '+', 'T2': '+'},
            net,
            output_folder='',
            search_depth=3,
            output=False,
        )
        assert tp == 2
        assert fp == 0
        assert validated == {
            ('S1', '-component>', 'COMP1'),
            ('COMP1', '-a>', 'T1'),
            ('S2', '-component>', 'COMP2'),
            ('COMP2', '-a|', 'T2'),
        }

    def test_collider_yields_empty_causal_paths(self) -> None:
        """An undirected collider U -> L <- D has no directed causal path."""
        net = {
            'U': {('-a>', 'L')},
            'D': {('-a>', 'L')},
        }
        tp, fp, validated = find_consistent_paths(
            {'U': '+'},
            {'D': '+'},
            net,
            output_folder='',
            search_depth=3,
            output=False,
        )
        assert tp == 0
        assert fp == 0
        assert validated == set()
