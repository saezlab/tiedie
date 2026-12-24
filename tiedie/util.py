import re
import sys
import math
import random
from collections import deque

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


# Pre-compiled interaction classification regexes
_COMPONENT_RE = re.compile(r'^-?component>$')
_REWIRED_AC_RE = re.compile(r'^-?REWIRED>$')
_REWIRED_IN_RE = re.compile(r'^-?REWIRED\|$')
_ACTIVATING_RE = re.compile(r'^-?(\S+)>$')
_INACTIVATING_RE = re.compile(r'^-?(\S+)\|$')
_REWIRED_RE = re.compile(r'REWIRED')


def parse_heats(file, network_nodes=None):
    """Parse input heats file in tab-separated format.

    Supports 2-column (``<gene> <heat>``) and 3-column
    (``<gene> <heat> <sign (+/-)>``) files. Blank lines are skipped.

    Args:
        file: Path to the input heats file.
        network_nodes: Optional set of valid network nodes; genes not in
            ``network_nodes`` are ignored with a warning to stderr.

    Returns:
        Tuple ``(heats, signs)`` mapping gene names to float heats and sign strings.
    """
    heats = {}
    signs = {}
    try:
        fh = open(file)
    except OSError as e:
        raise OSError(f"Error: can't open file: {file}") from e

    with fh:
        for lineno, line in enumerate(fh, start=1):
            stripped = line.strip()
            if not stripped:
                continue
            parts = stripped.split('\t')
            if len(parts) < 2 or len(parts) > 3:
                raise ValueError(
                    f'Malformed heat file {file} at line {lineno}: '
                    f'expected 2 or 3 tab-separated columns, got {len(parts)}'
                )

            prot = parts[0]
            if network_nodes is not None and prot not in network_nodes:
                sys.stderr.write(
                    f'Warning: input heat node {prot} not in the network '
                    'and will be ignored...\n'
                )
                continue

            try:
                heat_val = float(parts[1])
            except ValueError as e:
                raise ValueError(
                    f'Error: non float heat value on line {lineno} gene {prot}'
                ) from e

            if len(parts) == 3:
                sign = parts[2]
                if sign not in ('+', '-'):
                    raise ValueError(
                        f'Error: invalid value for heat sign on line '
                        f'{lineno}: {sign!r}'
                    )
                signs[prot] = sign

            heats[prot] = heat_val

    return (heats, signs)


def edgelist_to_nodes(list):
    """Convert edge list to set of nodes.

    Args:
        list: A list of edges in (source, interaction, target) string form.

    Returns:
        A set object of nodes in the input network.

    Example:
        ```python
        edgelist_to_nodes([("A", "i>", "B"), ("B", "-a>", "C")])
        # Returns: {'A', 'B', 'C'}
        ```
    """

    nodes = set()
    for source, i, target in list:
        nodes.add(source)
        nodes.add(target)

    return nodes


def classify_interaction(i):
    """Classify an interaction type string.

    Args:
        i: Interaction type string (e.g., "-a>", "-t|", "inhibits|", "component>").

    Returns:
        Tuple of ``(activation_type, description)`` where ``activation_type`` is
        ``-1`` (inhibition), ``0`` (neutral/component), or ``1`` (activation).

    Example:
        ```python
        classify_interaction("component>")  # Returns: (0, 'component')
        classify_interaction("-a>")         # Returns: (1, 'a')
        classify_interaction("-t>")         # Returns: (1, 't')
        classify_interaction("-t|")         # Returns: (-1, 't')
        classify_interaction("-a|")         # Returns: (-1, 'a')
        ```
    """
    if _COMPONENT_RE.match(i):
        return (0, 'component')
    if _REWIRED_AC_RE.match(i):
        return (1, 'REWIRED')
    if _REWIRED_IN_RE.match(i):
        return (-1, 'REWIRED')
    m = _ACTIVATING_RE.match(i)
    if m:
        return (1, m.group(1))
    m = _INACTIVATING_RE.match(i)
    if m:
        return (-1, m.group(1))
    # Default to activating link for undirected/other protein interaction types
    return (1, 'INTERACTS')


def get_out_degrees(network):
    """Get the out-degree of each node in the network.

    Args:
        network: Dict mapping source nodes to sets of (interaction, target) tuples.

    Returns:
        Dict mapping each node to its out-degree.

    Example:
        ```python
        network = {
            'S1': {('a>', 'T1')},
            'S2': {('a>', 'T2'), ('a|', 'T3')},
            'T1': {('t|', 'T2')},
        }
        get_out_degrees(network)
        # Returns: {'S1': 1, 'S2': 2, 'T1': 1, 'T2': 0, 'T3': 0}
        ```
    """
    outDegrees = {}
    for s in network:
        outDegrees[s] = len(network[s])
        for i, t in network[s]:
            if t not in outDegrees:
                outDegrees[t] = 0

    return outDegrees


def edges_to_degrees(edges):
    """Convert edge list to node degree counts.

    Args:
        edges: List of (source, target) tuples.

    Returns:
        Dict mapping each node to its total degree.

    Example:
        ```python
        edges_to_degrees([("A", "B"), ("B", "C")])
        # Returns: {'A': 1, 'B': 2, 'C': 1}
        ```
    """

    nodes = {}
    for s, t in edges:
        if s not in nodes:
            nodes[s] = {}
        if t not in nodes:
            nodes[t] = {}

        nodes[s][t] = 1
        nodes[t][s] = 1

    sizes = {}
    for n in nodes:
        sizes[n] = len(nodes[n])

    return sizes


def is_rewired(i):
    """Check if interaction type indicates a rewired edge."""
    return bool(_REWIRED_RE.search(i))


def compute_backward_distances(net, target_set, max_depth, target_signs=None):
    """Compute shortest valid directed distance from nodes to ``target_set``.

    Only traverses non-component edges (``classify_interaction(i)[0] != 0``)
    and enforces that transcriptional edges (``mode == 't'``) may only be
    used on the final hop directly into a target.

    Args:
        net: Directed network dict ``{source: set((interaction, target))}``.
        target_set: Set of target node names.
        max_depth: Maximum search depth.
        target_signs: Optional dict mapping target names to expected numeric
            signs (``+1``/``-1``). When provided, returns sign-aware distances
            keyed by ``(node, sign)``; otherwise returns node-only ``{node: dist}``.

    Returns:
        Dict mapping reachable states (``(node, sign)`` or ``node``) to their
        minimum valid hop distance to ``target_set``.
    """
    rev_adj = {}
    for src, edges in net.items():
        for interaction, tgt in edges:
            i_type, mode = classify_interaction(interaction)
            rev_adj.setdefault(tgt, []).append((src, i_type, mode))

    if target_signs is not None:
        dist = {}
        queue = deque()
        for t in target_set:
            if t in target_signs:
                state = (t, target_signs[t])
                dist[state] = 0
                queue.append(state)
            else:
                for sgn in (1, -1):
                    state = (t, sgn)
                    dist[state] = 0
                    queue.append(state)

        while queue:
            node, sign = queue.popleft()
            d = dist[(node, sign)]
            if d >= max_depth:
                continue
            for prev, i_type, mode in rev_adj.get(node, ()):
                # Transcriptional edges can only be the final edge into a target (d == 0)
                if mode == 't' and d > 0:
                    continue
                # Neutral component edges (i_type == 0) preserve sign like +1
                prev_sign = sign if i_type >= 0 else -sign
                prev_state = (prev, prev_sign)
                if prev_state not in dist:
                    dist[prev_state] = d + 1
                    queue.append(prev_state)
        return dist

    dist = {}
    queue = deque()
    for t in target_set:
        dist[t] = 0
        queue.append(t)

    while queue:
        node = queue.popleft()
        d = dist[node]
        if d >= max_depth:
            continue
        for prev, _i_type, mode in rev_adj.get(node, ()):
            if mode == 't' and d > 0:
                continue
            if prev not in dist:
                dist[prev] = d + 1
                queue.append(prev)

    return dist


def search_dfs(
    source,
    action,
    discovered,
    linker_nodes,
    target_set,
    net,
    gene_states,
    transcriptional_signs,
    depth,
    truePaths,
    falsePaths,
    falsePathStatus,
    visited=None,
    bwd_dist=None,
):
    """Perform cycle-free depth-first search along sign-consistent directed paths.

    Args:
        source: Current source node name.
        action: Propagated signal sign (``+1`` or ``-1``).
        discovered: Set populated in-place with validated ``(src, interaction, tgt)`` edges.
        linker_nodes: Set of edges along the current path since the last validated target.
        target_set: Set of downstream target node names.
        net: Directed network dict ``{source: set((interaction, target))}``.
        gene_states: Dict of numeric states (``+1``/``-1``) for upstream/all genes.
        transcriptional_signs: Dict of numeric downstream target states (``+1``/``-1``).
        depth: Remaining search depth.
        truePaths: List appended with targets reached via non-rewired consistent paths.
        falsePaths: List appended with targets reached via rewired consistent paths.
        falsePathStatus: Whether any edge already on the current path was rewired.
        visited: Optional set of nodes already on the current path (for cycle detection).
        bwd_dist: Optional dict from ``compute_backward_distances`` (either
            sign-aware ``{(node, sign): dist}`` or ``{node: dist}``).
    """
    if depth <= 0 or source not in net:
        return

    if visited is None:
        visited = {source}

    remaining_after = depth - 1
    sign_aware_bwd = (
        bwd_dist is not None
        and len(bwd_dist) > 0
        and isinstance(next(iter(bwd_dist)), tuple)
    )

    for interaction, target in net[source]:
        # Prevent cycles along the current simple path
        if target in visited:
            continue

        path_status = falsePathStatus or is_rewired(interaction)
        i_type, post_t_type = classify_interaction(interaction)

        # Activating (+1) and neutral complex-membership (0) edges preserve sign;
        # inhibiting (-1) edges invert sign.
        action_this_target = action if i_type >= 0 else -action

        # Prune branches that cannot reach any sign-consistent target within remaining depth
        if bwd_dist is not None:
            if sign_aware_bwd:
                min_hops = bwd_dist.get((target, action_this_target))
            else:
                min_hops = bwd_dist.get(target)
            if min_hops is None or min_hops > remaining_after:
                continue

        # Prefer downstream transcriptional_signs over gene_states so overlapping
        # upstream/downstream nodes keep their downstream target sign.
        if target in transcriptional_signs:
            this_state = transcriptional_signs[target]
        else:
            this_state = gene_states.get(target)

        if target in target_set and this_state is not None:
            if action_this_target == this_state:
                discovered.update(linker_nodes)
                discovered.add((source, interaction, target))
                new_linkers = set()

                if path_status:
                    falsePaths.append(target)
                else:
                    truePaths.append(target)
            else:
                # Do not continue propagating a contradicted signal through an
                # observed downstream target with the opposite measured state.
                continue
        else:
            new_linkers = linker_nodes | {(source, interaction, target)}

        # Transcriptional edges terminate the signaling cascade
        if post_t_type == 't' or remaining_after == 0:
            continue

        visited.add(target)
        try:
            search_dfs(
                target,
                action_this_target,
                discovered,
                new_linkers,
                target_set,
                net,
                gene_states,
                transcriptional_signs,
                remaining_after,
                truePaths,
                falsePaths,
                path_status,
                visited=visited,
                bwd_dist=bwd_dist,
            )
        finally:
            visited.remove(target)


def classify_state(up_signs, down_signs):
    """Build a hash of putative effects of perturbations and inferred transcription activity.

    Args:
        up_signs: Dict mapping upstream genes to their signs ('+' or '-').
        down_signs: Dict mapping downstream genes to their signs ('+' or '-').

    Returns:
        Tuple of (gene_states, transcription_states) dicts with numeric values (1 or -1).

    Example:
        ```python
        classify_state({'A': '+', 'B': '+'}, {'B': '-', 'C': '-'})
        # Returns: ({'A': 1, 'B': 1, 'C': -1}, {'B': -1, 'C': -1})
        ```
    """

    c = {}
    t_states = {}
    # The order matters here:
    for gene in down_signs:
        if down_signs[gene] == '+':
            c[gene] = 1
            t_states[gene] = 1
        else:
            c[gene] = -1
            t_states[gene] = -1

    # The order matters here:
    for gene in up_signs:
        if up_signs[gene] == '+':
            c[gene] = 1
        else:
            c[gene] = -1

    return (c, t_states)


def parse_net(network):
    """Build a directed network from a ``.sif`` file.

    Args:
        network: Path to tab-separated ``.sif`` file (``<source> <interaction> <target>``).

    Returns:
        Dict mapping ``source`` to ``set((interaction, target), ...)``.
    """
    net = {}
    with open(network) as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            parts = stripped.split('\t')
            if len(parts) < 3:
                continue
            source, interaction, target = parts[0], parts[1], parts[2]
            net.setdefault(source, set()).add((interaction, target))

    return net


def find_linker_cutoff(
    source_set, target_set, up_heat_diffused, down_heat_diffused, size
):
    """Find a scale-invariant heat threshold yielding a linker set of the given size.

    Args:
        source_set: Set or iterable of source node names.
        target_set: Set or iterable of target node names.
        up_heat_diffused: Dict mapping nodes to upstream diffused heat values.
        down_heat_diffused: Dict mapping nodes to downstream diffused heat values,
            or ``None`` for single-source diffusion.
        size: Relative size of the linker set (compared to input set size).

    Returns:
        Tuple of ``(cutoff_threshold, relevance_score)``.

    Example:
        ```python
        find_linker_cutoff(
            source_set={'A', 'B'},
            target_set={'X', 'Y'},
            up_heat_diffused={'A': 1.0, 'B': 1.1, 'C': 0.5, 'D': 0.4},
            down_heat_diffused={'X': 2.0, 'Y': 2.1, 'C': 0.7, 'D': 0.5},
            size=0.2,
        )
        # Returns: (0.5, 0.16666666666666666)
        ```
    """
    if down_heat_diffused is None:
        return find_linker_cutoff_single(source_set, up_heat_diffused, size)

    return find_linker_cutoff_multi(
        source_set,
        target_set,
        up_heat_diffused,
        down_heat_diffused,
        size,
    )


def find_linker_cutoff_single(source_set, up_heat_diffused, size):
    """Find a scale-invariant cutoff for single-source diffusion in O(N)."""
    if size <= 0:
        return (float('inf'), 0.0)

    src = set(source_set)
    if not src:
        return (float('inf'), 0.0)

    non_source = np.fromiter(
        (
            float(heat)
            for gene, heat in up_heat_diffused.items()
            if gene not in src
        ),
        dtype=np.float64,
    )
    non_source = non_source[np.isfinite(non_source) & (non_source > 0.0)]
    n_non = non_source.size
    if n_non == 0:
        return (float('inf'), 0.0)

    k = int(math.floor(size * len(src))) + 1
    idx = max(0, n_non - k)
    cutoff = float(np.partition(non_source, idx)[idx])
    return (cutoff, 0.0)


def find_linker_cutoff_batch(H_up, h_down, up_masks, down_mask, size):
    """Vectorized O(P * N) scale-invariant linker cutoff and score computation.

    Uses the exact identities ``f1 & f2 = {min(h1, h2) >= tau}`` and
    ``f1 | f2 = {max(h1, h2) >= tau}`` together with ``np.partition``
    (Quickselect) so cutoffs are exact and completely scale-invariant.

    Args:
        H_up: ``(N, P)`` float64 array of diffused upstream heats.
        h_down: ``(N,)`` float64 array of diffused downstream heats.
        up_masks: ``(N, P)`` boolean mask of upstream seed positions.
        down_mask: ``(N,)`` boolean mask of downstream seed positions.
        size: Relative linker set size factor.

    Returns:
        Tuple ``(cutoffs, scores)`` of shape ``(P,)`` float64 arrays.
    """
    H_up = np.asarray(H_up, dtype=np.float64)
    h_down = np.asarray(h_down, dtype=np.float64)
    up_masks = np.asarray(up_masks, dtype=bool)
    down_mask = np.asarray(down_mask, dtype=bool)

    n_perms = H_up.shape[1]
    if size <= 0 or n_perms == 0:
        return (
            np.full(n_perms, np.inf, dtype=np.float64),
            np.zeros(n_perms, dtype=np.float64),
        )

    m = np.minimum(H_up, h_down[:, None])
    M = np.maximum(H_up, h_down[:, None])
    input_masks = up_masks | down_mask[:, None]

    cutoffs = np.empty(n_perms, dtype=np.float64)
    scores = np.empty(n_perms, dtype=np.float64)

    for j in range(n_perms):
        in_mask = input_masks[:, j]
        n_in = int(np.count_nonzero(in_mask))
        if n_in == 0:
            cutoffs[j] = np.inf
            scores[j] = 0.0
            continue

        m_non = m[~in_mask, j]
        # Exclude missing (-inf) and zero-heat nodes (e.g. disconnected components)
        m_pos = m_non[np.isfinite(m_non) & (m_non > 0.0)]
        n_pos = m_pos.size
        if n_pos == 0:
            cutoffs[j] = np.inf
            scores[j] = 0.0
            continue

        k = int(math.floor(size * n_in)) + 1
        idx = max(0, n_pos - k)
        tau = float(np.partition(m_pos, idx)[idx])
        conn = int(np.count_nonzero(m_pos >= tau))
        union = int(np.count_nonzero(M[:, j] >= tau))
        cutoffs[j] = tau
        scores[j] = (conn / float(union)) if union > 0 else 0.0

    return cutoffs, scores


def find_linker_cutoff_multi(
    source_set, target_set, up_heat_diffused, down_heat_diffused, size
):
    """Find scale-invariant linker cutoff for bidirectional heat diffusion in O(N)."""
    if size <= 0:
        return (float('inf'), 0.0)

    src = set(source_set)
    tgt = set(target_set)
    input_set = src | tgt
    if not input_set:
        return (float('inf'), 0.0)

    all_nodes = list(set(up_heat_diffused) | set(down_heat_diffused))
    if not all_nodes:
        return (float('inf'), 0.0)

    # Use -inf for missing entries so min >= tau requires presence in both sets
    # and max >= tau captures presence in either set.
    h1 = np.fromiter(
        (float(up_heat_diffused.get(n, -np.inf)) for n in all_nodes),
        dtype=np.float64,
        count=len(all_nodes),
    )
    h2 = np.fromiter(
        (float(down_heat_diffused.get(n, -np.inf)) for n in all_nodes),
        dtype=np.float64,
        count=len(all_nodes),
    )
    in_mask = np.fromiter(
        (n in input_set for n in all_nodes),
        dtype=bool,
        count=len(all_nodes),
    )

    m = np.minimum(h1, h2)
    M = np.maximum(h1, h2)
    m_non = m[~in_mask]
    m_pos = m_non[np.isfinite(m_non) & (m_non > 0.0)]
    n_pos = m_pos.size
    if n_pos == 0:
        return (float('inf'), 0.0)

    k = int(math.floor(size * len(input_set))) + 1
    idx = max(0, n_pos - k)
    tau = float(np.partition(m_pos, idx)[idx])
    conn = int(np.count_nonzero(m_pos >= tau))
    union = int(np.count_nonzero(M >= tau))
    score = (conn / float(union)) if union > 0 else 0.0
    return (tau, score)


def score_linkers(
    heats1, sorted1, heats2, sorted2, sourceSet, targetSet, cutoff, size
):
    """Compute relevance score and relative linker fraction at ``cutoff``.

    Args:
        heats1: Diffused upstream heat dict.
        sorted1: Upstream nodes sorted descending by heat (kept for API compatibility).
        heats2: Diffused downstream heat dict.
        sorted2: Downstream nodes sorted descending by heat (kept for API compatibility).
        sourceSet: Set of source node names.
        targetSet: Set of target node names.
        cutoff: Heat threshold (inclusive, ``>= cutoff``).
        size: Target linker size factor.

    Returns:
        Tuple ``(score, size_frac)``.
    """
    f1 = set()
    for node in sorted1:
        if heats1[node] < cutoff:
            break
        f1.add(node)

    f2 = set()
    for node in sorted2:
        if heats2[node] < cutoff:
            break
        f2.add(node)

    union = f1 | f2
    intersection = f1 & f2
    input_union = set(sourceSet) | set(targetSet)
    connecting = intersection - input_union

    score = (len(connecting) / float(len(union))) if union else 0.0
    denom = float(len(input_union)) * float(size)
    size_frac = (len(connecting) / denom) if denom > 0 else 0.0
    return (score, size_frac)


def score_linkers_multi(input_heats, min_heats, cutoff, size, max_heats=None):
    """Score linkers at ``cutoff`` for an arbitrary number of input heat sets.

    Args:
        input_heats: Dict mapping set names to dicts of input heats.
        min_heats: Dict mapping nodes to minimum (or combined) linker heats.
        cutoff: Heat threshold (inclusive, ``>= cutoff``).
        size: Relative linker set size factor.
        max_heats: Optional dict mapping nodes to maximum diffused heat across
            input sets so the denominator uses the true union ``|R_1 U ... U R_k|``.

    Returns:
        Tuple ``(score, size_frac)``.
    """
    all_inputs = set()
    for heats in input_heats.values():
        all_inputs.update(heats.keys())

    all_linkers = {gene for gene, heat in min_heats.items() if heat >= cutoff}
    connecting = all_linkers - all_inputs

    if max_heats is not None:
        union_size = sum(1 for heat in max_heats.values() if heat >= cutoff)
    else:
        union_size = len(all_linkers)

    score = (len(connecting) / float(union_size)) if union_size > 0 else 0.0
    denom = float(len(all_inputs)) * float(size)
    size_frac = (len(connecting) / denom) if denom > 0 else 0.0
    return (score, size_frac)


def get_min_heats(diffused):
    """Return the minimum heat per gene across all diffused heat dicts.

    Genes missing from any diffused set are treated as having heat ``0.0``.

    Args:
        diffused: Dict ``{set_name: {gene: heat}}``.

    Returns:
        Dict mapping each gene to its minimum heat across all sets.
    """
    if not diffused:
        return {}

    all_genes = set()
    for heats in diffused.values():
        all_genes.update(heats.keys())

    return {
        gene: min(float(heats.get(gene, 0.0)) for heats in diffused.values())
        for gene in all_genes
    }


def get_max_heats(diffused):
    """Return the maximum heat per gene across all diffused heat dicts.

    Genes missing from any diffused set are treated as having heat ``0.0``.

    Args:
        diffused: Dict ``{set_name: {gene: heat}}``.

    Returns:
        Dict mapping each gene to its maximum heat across all sets.
    """
    if not diffused:
        return {}

    all_genes = set()
    for heats in diffused.values():
        all_genes.update(heats.keys())

    return {
        gene: max(float(heats.get(gene, 0.0)) for heats in diffused.values())
        for gene in all_genes
    }


def filter_linkers(up_heats_diffused, down_heats_diffused, cutoff):
    """Return nodes meeting ``min(up, down) >= cutoff`` and all linker heats.

    Args:
        up_heats_diffused: Dict mapping nodes to upstream diffused heats.
        down_heats_diffused: Dict mapping nodes to downstream diffused heats,
            or ``None`` for single-source diffusion.
        cutoff: Inclusive minimum heat threshold (``>= cutoff``).

    Returns:
        Tuple ``(filtered_nodes, linker_heats)``.
    """
    if down_heats_diffused is None:
        linkers = dict(up_heats_diffused)
        filtered = [node for node, heat in linkers.items() if heat >= cutoff]
        return (filtered, linkers)

    linkers = {}
    filtered = []
    for node, up_heat in up_heats_diffused.items():
        if node not in down_heats_diffused:
            continue
        min_heat = min(up_heat, down_heats_diffused[node])
        linkers[node] = min_heat
        if min_heat >= cutoff:
            filtered.append(node)

    return (filtered, linkers)


def map_ugraph_to_network(edge_list, network):
    """Map undirected edges to the directed network format in O(E).

    Args:
        edge_list: Iterable of ``(s, t)`` edge pairs.
        network: Directed network dict ``{source: set((interaction, target), ...)}``.

    Returns:
        Directed subnetwork dict containing all matching directed edges.
    """
    allowed_pairs = set()
    endpoints = set()
    for s, t in edge_list:
        allowed_pairs.add((s, t))
        allowed_pairs.add((t, s))
        endpoints.add(s)
        endpoints.add(t)

    subnetwork = {}
    for u in endpoints:
        if u not in network:
            continue
        for interaction, v in network[u]:
            if (u, v) in allowed_pairs:
                subnetwork.setdefault(u, set()).add((interaction, v))

    return subnetwork


def connected_subnets(network, subnet_nodes, seed_sets=None):
    """Extract directed edges in bridging or largest connected component(s).

    Uses ``scipy.sparse.csgraph.connected_components`` directly on integer
    node indices without constructing intermediate NetworkX objects.

    Args:
        network: Dict mapping source nodes to sets of ``(interaction, target)`` tuples.
        subnet_nodes: Set of nodes to induce the subgraph on.
        seed_sets: Optional sequence of two or more seed sets (e.g.
            ``(up_set, down_set)``). When provided, returns edges from **all**
            connected components that intersect every seed set (retaining
            parallel bridging pathways and returning an empty set if no
            component bridges all seed sets). When ``None``, returns edges from
            the single largest connected component (with deterministic
            lexicographic tie-breaking).

    Returns:
        Set of ``(source, target)`` edge tuples.

    Example:
        ```python
        network = {
            'S1': {('a>', 'T1')},
            'S2': {('a>', 'T2')},
            'T1': {('t|', 'T2')},
            'T2': {('a>', 'T1')},
            'T3': {('t>', 'G5')},
        }
        connected_subnets(network, {'S1', 'T1', 'T2', 'T3', 'G5'})
        # Returns: {('S1', 'T1'), ('T1', 'T2'), ('T2', 'T1')}
        ```
    """
    node_set = set(subnet_nodes)
    edgelist = set()
    active_nodes = set()

    for s, targets in network.items():
        if s not in node_set:
            continue
        for _i, t in targets:
            if s == t or t not in node_set:
                continue
            edgelist.add((s, t))
            active_nodes.add(s)
            active_nodes.add(t)

    if not edgelist:
        return set()

    ordered_nodes = sorted(active_nodes)
    node2idx = {n: i for i, n in enumerate(ordered_nodes)}
    n_active = len(ordered_nodes)

    rows = np.fromiter(
        (node2idx[s] for s, _t in edgelist), dtype=np.int32, count=len(edgelist)
    )
    cols = np.fromiter(
        (node2idx[t] for _s, t in edgelist), dtype=np.int32, count=len(edgelist)
    )
    adj = csr_matrix(
        (np.ones(len(edgelist), dtype=np.int8), (rows, cols)),
        shape=(n_active, n_active),
    )
    n_comp, comp_labels = connected_components(
        adj, directed=False, return_labels=True
    )

    components = [set() for _ in range(n_comp)]
    for node, cid in zip(ordered_nodes, comp_labels, strict=True):
        components[int(cid)].add(node)

    if seed_sets is not None:
        seed_groups = [set(s) for s in seed_sets]
        bridging = [
            c for c in components if all(bool(c & sg) for sg in seed_groups)
        ]
        if not bridging:
            return set()
        validated_nodes = set().union(*bridging)
    else:
        validated_nodes = min(components, key=lambda c: (-len(c), min(c)))

    return {
        (s, t)
        for s, t in edgelist
        if s in validated_nodes and t in validated_nodes
    }


def connected_nodes(network, hot_nodes):
    """Call connected_subnets to restrict to connected nodes, and return just the nodes
    filtered in this step
    """

    nodes = set()
    for s, t in connected_subnets(network, hot_nodes):
        nodes.add(s)
        nodes.add(t)
    return nodes


def run_pcst(up_heats, down_heats, linker_genes, network_file):
    """Legacy PCST wrapper (removed in TieDIE v2).

    The legacy ``span.R`` / Bioconductor ``BioNet`` script was removed when
    porting TieDIE to pure Python.
    """
    raise NotImplementedError(
        'PCST subnetwork extraction (legacy R/BioNet span.R) was removed '
        'in TieDIE v2.'
    )


def write_network(net, out_file):
    """Write network to SIF file format in deterministic sorted order."""
    with open(out_file, 'w') as out:
        for source in sorted(net):
            for interaction, target in sorted(net[source]):
                out.write('\t'.join([source, interaction, target]) + '\n')


def random_subnet(network, num_sources):
    """Take a random sample of source nodes of the specified size from ``network``."""
    sub = {}
    for source in random.sample(list(network.keys()), num_sources):
        sub[source] = network[source]

    return sub


def write_el(el, so, down_set, out_file):
    """Write edge list to file in deterministic sorted order."""
    with open(out_file, 'w') as out:
        for source, interaction, target in sorted(el):
            out.write('\t'.join([source, interaction, target]) + '\n')

    if so is None or down_set is None:
        return

    with open(out_file + '.txt', 'w') as out:
        set2 = {
            target for _source, _interaction, target in el if target in down_set
        }
        out.write(so + '\t' + '\t'.join(sorted(set2)) + '\n')


def write_na_file(file_name, hash_values, attr_name):
    """Write out a node-attribute file with header ``attr_name``."""
    try:
        fh = open(file_name, 'w')
    except OSError as e:
        raise OSError(
            f"Error: couldn't open output NA file for writing: {file_name}"
        ) from e

    with fh:
        fh.write(attr_name + '\n')
        for key, val in hash_values.items():
            try:
                float(val)
            except ValueError as e:
                raise ValueError(
                    f'Error: bad input value for {key}: {val!r}'
                ) from e

            fh.write(f'{key} = {val}\n')


def sample_heats(heats):
    """Randomly sample 80% of heats for bootstrapping."""
    ss = int(len(heats) * 0.8)
    keys = random.sample(list(heats.keys()), ss)
    return {k: heats[k] for k in keys}


def get_network_nodes(network):
    """Return the set of all nodes appearing in ``network``."""
    nodes = set()
    for s, targets in network.items():
        nodes.add(s)
        for _i, t in targets:
            nodes.add(t)
    return nodes


def normalize_heats(data):
    """Normalize absolute value sum of ``data`` to 1000 (returns zeros if sum is 0)."""
    FACTOR = 1000.0
    total = sum(abs(val) for val in data.values())
    if total == 0.0:
        return dict.fromkeys(data, 0.0)

    return {event: FACTOR * abs(val) / total for event, val in data.items()}
