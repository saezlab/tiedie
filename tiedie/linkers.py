import sys
import math

import numpy as np

from .util import connected_subnets, map_ugraph_to_network


def get_product(diffused):
    """Compute product of heat values across all diffused sets.

    Genes missing from any input set are treated as having heat ``0.0``.
    """
    if not diffused:
        return {}

    all_genes = set()
    for heats in diffused.values():
        all_genes.update(heats.keys())

    gene_products = {}
    for gene in all_genes:
        product = 1.0
        for heats in diffused.values():
            if gene not in heats:
                product = 0.0
                break
            product *= float(heats[gene])
        gene_products[gene] = product

    return gene_products


def get_min_heats(consider_top, diffused):
    """Return the minimum among the top ``consider_top`` heats per gene.

    Missing entries in any diffused set are treated as ``0.0``.

    Args:
        consider_top: Number of top diffused sets to consider (``>= 1``).
        diffused: Dict ``{set_name: {gene: heat}}``.

    Returns:
        Dict mapping each gene to the minimum of its top ``consider_top`` heats.
    """
    if consider_top <= 0:
        raise ValueError(f'consider_top must be >= 1, got {consider_top}')
    if not diffused:
        return {}

    n_sets = len(diffused)
    k = min(int(consider_top), n_sets)
    all_genes = set()
    for heats in diffused.values():
        all_genes.update(heats.keys())

    min_gene_values = {}
    for gene in all_genes:
        values = [float(heats.get(gene, 0.0)) for heats in diffused.values()]
        values.sort(reverse=True)
        min_gene_values[gene] = values[k - 1]

    return min_gene_values


def get_max_heats(consider_top, diffused):
    """Return the maximum heat per gene across all diffused sets (union statistic).

    Missing entries in any diffused set are treated as ``0.0``.

    Args:
        consider_top: Retained for API symmetry with ``get_min_heats`` (must be ``>= 1``).
        diffused: Dict ``{set_name: {gene: heat}}``.

    Returns:
        Dict mapping each gene to its global maximum heat across all sets.
    """
    if consider_top <= 0:
        raise ValueError(f'consider_top must be >= 1, got {consider_top}')
    if not diffused:
        return {}

    all_genes = set()
    for heats in diffused.values():
        all_genes.update(heats.keys())

    return {
        gene: max(float(heats.get(gene, 0.0)) for heats in diffused.values())
        for gene in all_genes
    }


def extract_subnetwork(
    network, input_heats, diffused_heats, size_control, opts
):
    """Generate a spanning subnetwork from multiple input and diffused heat sets.

    Uses exact O(N) scale-invariant Quickselect thresholding without hardcoded
    epsilons.

    Args:
        network: Dict mapping source nodes to sets of ``(interaction, target)`` tuples.
        input_heats: Dict of input heat sets by name (e.g., ``'source'``, ``'target'``).
        diffused_heats: Dict of diffused heat values by input set name.
        size_control: Size control factor for linker cutoff.
        opts: Additional options dict.

    Returns:
        Tuple of ``(subnetwork, node_set, linker_heats, linker_cutoff)``.
    """
    consider = len(input_heats)
    linker_heats = get_min_heats(consider, diffused_heats)

    input_genes = set()
    for heats in input_heats.values():
        input_genes.update(heats.keys())

    if size_control <= 0 or not input_genes:
        linker_cutoff = float('inf')
        linkers = set()
    else:
        non_input_vals = np.fromiter(
            (float(h) for g, h in linker_heats.items() if g not in input_genes),
            dtype=np.float64,
        )
        non_input_vals = non_input_vals[
            np.isfinite(non_input_vals) & (non_input_vals > 0.0)
        ]
        if non_input_vals.size == 0:
            linker_cutoff = float('inf')
            linkers = set()
        else:
            k = int(math.floor(size_control * len(input_genes))) + 1
            idx = max(0, non_input_vals.size - k)
            linker_cutoff = float(np.partition(non_input_vals, idx)[idx])
            linkers = {
                gene
                for gene, heat in linker_heats.items()
                if heat >= linker_cutoff
            }

    active_nodes = linkers | input_genes
    seed_sets = (
        tuple(set(heats.keys()) for heats in input_heats.values())
        if len(input_heats) >= 2
        else None
    )
    ugraph = connected_subnets(network, active_nodes, seed_sets=seed_sets)
    if len(ugraph) == 0:
        sys.stderr.write(
            "Couldn't find any linking graph at this size setting!\n"
        )
    subnet_soln = map_ugraph_to_network(ugraph, network)

    subnet_soln_nodes = set()
    for s, targets in subnet_soln.items():
        subnet_soln_nodes.add(s)
        for _i, t in targets:
            subnet_soln_nodes.add(t)

    return (subnet_soln, subnet_soln_nodes, linker_heats, linker_cutoff)


def linker_score(input_heats, min_heats, cutoff, size, max_heats=None):
    """Compute relevance score and relative linker fraction at ``cutoff``.

    Args:
        input_heats: Dict of input heat sets by name.
        min_heats: Dict mapping nodes to minimum/combined linker heats.
        cutoff: Inclusive heat threshold (``>= cutoff``).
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
