"""TieDIE: Tied Diffusion for Network Discovery

Command-line interface for the TieDIE algorithm.

Authors:
    Evan Paull (epaull@soe.ucsc.edu)

Minimum Inputs:
    - separate source/target input heat files: tab-separated, 3 columns each
      with <gene> <input heat> <sign (+/-)>
    - a search pathway in .sif format (geneA <interaction> geneB)

Outputs:
    Creates a directory in the current working directory, and writes all
    output to that. Information and warnings are logged to standard error.
"""

import os
import re
import sys
import argparse

import numpy as np

from .ppr import PprDiffuser
from .util import (
    run_pcst,
    write_el,
    parse_net,
    search_dfs,
    parse_heats,
    write_na_file,
    write_network,
    classify_state,
    filter_linkers,
    get_out_degrees,
    normalize_heats,
    connected_subnets,
    get_network_nodes,
    find_linker_cutoff,
    map_ugraph_to_network,
    find_linker_cutoff_batch,
    compute_backward_distances,
)
from .kernel import Kernel
from .permute import NetBalancedPermuter
from .master_reg import ActivityScores
from .kernel_scipy import ScipyKernel


_UNSAFE_FILENAME_RE = re.compile(r'[^A-Za-z0-9._-]+')


def _sanitize_filename(name):
    """Sanitize a biological node name for safe use as a single filename."""
    sanitized = _UNSAFE_FILENAME_RE.sub('_', name).strip('._')
    return sanitized or 'node'


def _score_at_cutoff(
    up_heats, down_heats, up_heats_diffused, down_heats_diffused, cutoff
):
    """Compute relevance score ``|connecting| / |R_s U R_t|`` at a fixed cutoff."""
    input_union = set(up_heats) | set(down_heats)
    f1 = {n for n, h in up_heats_diffused.items() if h >= cutoff}
    f2 = {n for n, h in down_heats_diffused.items() if h >= cutoff}
    union = f1 | f2
    if not union:
        return 0.0
    connecting = (f1 & f2) - input_union
    return len(connecting) / float(len(union))


def _score_batch_at_cutoff(H_up, h_down, up_masks, down_mask, cutoff):
    """Vectorized relevance score at a fixed cutoff across ``P`` permutations."""
    m = np.minimum(H_up, h_down[:, None])
    M = np.maximum(H_up, h_down[:, None])
    non_input = ~(up_masks | down_mask[:, None])
    conn = np.count_nonzero((m >= cutoff) & non_input, axis=0)
    union = np.count_nonzero(M >= cutoff, axis=0)
    with np.errstate(divide='ignore', invalid='ignore'):
        scores = np.where(union > 0, conn / union.astype(np.float64), 0.0)
    return scores


def extract_subnetwork(
    up_heats,
    down_heats,
    up_heats_diffused,
    down_heats_diffused,
    size_control,
    set_alpha,
    network,
    use_pcst=False,
    network_file=None,
):
    """Generate a spanning subnetwork from the supplied inputs, diffused heats
    and size control cutoff.

    Args:
        up_heats: Upstream heats dict.
        down_heats: Downstream heats dict.
        up_heats_diffused: Diffused upstream heats dict.
        down_heats_diffused: Diffused downstream heats dict.
        size_control: Size control factor.
        set_alpha: Optional fixed linker cutoff override.
        network: Parsed directed network dict.
        use_pcst: Use Prize-Collecting Steiner Tree formulation.
        network_file: Path to network file (legacy parameter).

    Returns:
        Tuple of ``(spanning network, nodes in network, alpha score, linker scores)``.
    """
    if set_alpha is not None:
        linker_cutoff = float(set_alpha)
        alpha_score = _score_at_cutoff(
            up_heats,
            down_heats,
            up_heats_diffused,
            down_heats_diffused,
            linker_cutoff,
        )
    else:
        linker_cutoff, alpha_score = find_linker_cutoff(
            up_heats,
            down_heats,
            up_heats_diffused,
            down_heats_diffused,
            size_control,
        )

    linker_nodes, linker_scores = filter_linkers(
        up_heats_diffused,
        down_heats_diffused,
        linker_cutoff,
    )

    if use_pcst:
        ugraph = run_pcst(up_heats, down_heats, linker_nodes, network_file)
    else:
        nodes = set(up_heats) | set(down_heats) | set(linker_nodes)
        ugraph = connected_subnets(
            network,
            nodes,
            seed_sets=(set(up_heats), set(down_heats)),
        )

    if len(ugraph) == 0:
        sys.stderr.write(
            "Couldn't find any linking graph at this size setting!\n"
        )
        return (None, None, alpha_score, linker_scores)

    subnet_soln = map_ugraph_to_network(ugraph, network)

    subnet_soln_nodes = set()
    for s, targets in subnet_soln.items():
        subnet_soln_nodes.add(s)
        for _i, t in targets:
            subnet_soln_nodes.add(t)

    return (subnet_soln, subnet_soln_nodes, alpha_score, linker_scores)


def find_consistent_paths(
    up_signs,
    down_signs,
    search_network,
    output_folder,
    search_depth,
    output=True,
):
    """Filter the heat-generated network by searching for all sign-consistent
    directed paths from each source to each target gene.

    Args:
        up_signs: Dict with ``+``/``-`` signs for each upstream node.
        down_signs: Dict with ``+``/``-`` signs for each downstream node.
        search_network: Heat-derived directed subnetwork for DFS.
        output_folder: Directory for output ``.cn.sif`` files.
        search_depth: Maximum path depth.
        output: Whether to write output files to ``output_folder``.

    Returns:
        Tuple of ``(TP count, FP count, validated edge set)``.
    """
    gene_states, t_states = classify_state(up_signs, down_signs)
    validated = set()
    down_set = set(down_signs.keys())
    bwd_dist = compute_backward_distances(
        search_network, down_set, search_depth, target_signs=t_states
    )
    TP = 0
    FP = 0

    for source in up_signs:
        action = gene_states[source]
        falsePaths = []
        truePaths = []
        edges_this_source = set()

        search_dfs(
            source,
            action,
            edges_this_source,
            set(),
            down_set,
            search_network,
            gene_states,
            t_states,
            search_depth,
            truePaths,
            falsePaths,
            False,
            visited={source},
            bwd_dist=bwd_dist,
        )

        validated.update(edges_this_source)
        TP += len(truePaths)
        FP += len(falsePaths)

        if output:
            safe_name = _sanitize_filename(source)
            out_file = os.path.join(output_folder, f'{safe_name}.cn.sif')
            sys.stderr.write(
                f'Writing Single Causal Neighborhood to {out_file}\n'
            )
            write_el(edges_this_source, source, down_set, out_file)

    if output:
        out_file = os.path.join(output_folder, 'tiedie.cn.sif')
        sys.stderr.write(f'Writing Full Causal Neighborhood to {out_file}\n')
        write_el(validated, 'ALL', down_set, out_file)

    return (TP, FP, validated)


def score_subnet(subnet_soln_nodes, up_heats, down_heats, report_fh):
    """Score sets according to a Compactness Score that weighs the coverage of
    source and target sets while penalizing for the number of linker nodes
    needed to connect them.
    """
    S = set(up_heats.keys())
    T = set(down_heats.keys())
    C = subnet_soln_nodes.difference(S).difference(T)
    U = S.union(T)
    Sr = S.intersection(subnet_soln_nodes)
    Tr = T.intersection(subnet_soln_nodes)
    PENALTY_CONST = 0.1
    penalty = (float(len(C)) / len(U)) * PENALTY_CONST if U else 0.0
    s_cov = (float(len(Sr)) / len(S)) if S else 0.0
    t_cov = (float(len(Tr)) / len(T)) if T else 0.0
    score = s_cov / 2.0 + t_cov / 2.0 - penalty

    report_fh.write(f'{s_cov}\tof source nodes {len(Sr)} out of {len(S)}\n')
    report_fh.write(f'{t_cov}\tof target nodes {len(Tr)} out of {len(T)}\n')
    report_fh.write(f'And {len(C)} connecting nodes\n')

    return score


def create_parser():
    """Create argument parser for TieDIE CLI."""
    parser = argparse.ArgumentParser(
        description='TieDIE: Tied Diffusion for Network Discovery',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        '-n',
        '--network',
        required=True,
        help='.sif network file for the curated pathway to search',
    )
    parser.add_argument(
        '-u',
        '--up_heats',
        required=True,
        help='File with upstream heats: <gene> <heat> <sign (+/-)>',
    )
    parser.add_argument(
        '-d',
        '--down_heats',
        help='File with downstream heats: <gene> <heat> <sign (+/-)>',
    )
    parser.add_argument(
        '--d_expr',
        help='Differential expression file (alternative to --down_heats)',
    )
    parser.add_argument(
        '-k',
        '--kernel',
        help='Pre-computed heat diffusion kernel file',
    )
    parser.add_argument(
        '-s',
        '--size',
        type=float,
        default=1.0,
        help='Network size control factor (default: 1.0)',
    )
    parser.add_argument(
        '-a',
        '--alpha',
        type=float,
        default=None,
        help='Fixed linker heat cutoff (overrides size factor)',
    )
    parser.add_argument(
        '-c',
        '--depth',
        type=int,
        default=3,
        help='Search depth for causal paths (default: 3)',
    )
    parser.add_argument(
        '-p',
        '--permute',
        type=int,
        default=1000,
        help='Number of random permutations (default: 1000)',
    )
    parser.add_argument(
        '--seed',
        type=int,
        default=None,
        help='Random seed for reproducible permutation testing',
    )
    parser.add_argument(
        '-m',
        '--min_hub',
        type=int,
        help='Minimum genes in regulon for TF (required with --d_expr)',
    )
    parser.add_argument(
        '--pagerank',
        action='store_true',
        help='Use Personalized PageRank to diffuse',
    )
    parser.add_argument(
        '--pcst',
        action='store_true',
        help='Use Prize-Collecting Steiner Tree formulation (not currently supported)',
    )
    parser.add_argument(
        '--output_folder',
        default='TieDIE',
        help='Output folder (default: TieDIE)',
    )

    return parser


def main(args=None):
    """Main entry point for TieDIE CLI."""
    parser = create_parser()
    opts = parser.parse_args(args)

    # Input validation
    if opts.d_expr is None and opts.down_heats is None:
        parser.error('Must supply either --down_heats or --d_expr')

    if opts.down_heats is not None and opts.d_expr is not None:
        parser.error('Cannot supply both --down_heats and --d_expr')

    if opts.d_expr and not opts.min_hub:
        parser.error('--min_hub required when using --d_expr')

    if opts.pcst:
        parser.error(
            '--pcst is not supported in TieDIE v2 (legacy R/BioNet span.R '
            'was removed in the pure-Python port).'
        )

    if opts.permute < 0:
        parser.error('--permute must be >= 0')

    if opts.kernel is None and not opts.pagerank:
        sys.stderr.write(
            'Warning: No kernel file supplied, will use SCIPY to compute '
            'heat diffusion, t=0.1...\n'
        )

    # Parse network once
    sys.stderr.write('Parsing Network File..\n')
    network = parse_net(opts.network)
    network_nodes = get_network_nodes(network)

    # Parse upstream heats
    up_heats, up_signs = parse_heats(opts.up_heats, network_nodes)
    if not up_heats:
        sys.stderr.write(
            'Error: no upstream heat nodes matched the supplied network!\n'
        )
        sys.exit(1)
    up_heats = normalize_heats(up_heats)

    # Parse or compute downstream heats
    if opts.d_expr:
        raw_down = ActivityScores.find_regulators(
            network,
            opts.d_expr,
            min_hub=opts.min_hub,
            seed=opts.seed,
        )
        down_signs = {}
        down_heats = {}
        for g, h in raw_down.items():
            if g not in network_nodes:
                continue
            down_signs[g] = '-' if h < 0 else '+'
            down_heats[g] = abs(h)
    else:
        down_heats, down_signs = parse_heats(opts.down_heats, network_nodes)

    if not down_heats:
        sys.stderr.write(
            'Error: no downstream heat nodes matched the supplied network!\n'
        )
        sys.exit(1)
    down_heats = normalize_heats(down_heats)

    # Create output folder (supports nested paths)
    output_folder = opts.output_folder
    os.makedirs(output_folder, exist_ok=True)

    # Create diffuser
    if opts.pagerank:
        diffuser = PprDiffuser(network)
    elif opts.kernel is not None:
        sys.stderr.write('Loading Heat Diffusion Kernel..\n')
        diffuser = Kernel(opts.kernel)
    else:
        sys.stderr.write(
            'Using SCIPY sparse matrix exponential action, t=0.1...\n'
        )
        diffuser = ScipyKernel(network)

    # Validate kernel labels match network
    k_labels = diffuser.get_labels()
    if len(network_nodes) != len(k_labels) or len(
        network_nodes.intersection(k_labels)
    ) != len(k_labels):
        sys.stderr.write(
            'Error: the universe of gene/node labels in the network file '
            "doesn't match the supplied kernel file!\n"
        )
        sys.exit(1)

    # Diffuse heats
    sys.stderr.write('Diffusing Heats...\n')
    up_heats_diffused = diffuser.diffuse(up_heats, reverse=False)
    down_heats_diffused = diffuser.diffuse(down_heats, reverse=True)

    # Extract subnetwork
    subnet_soln, subnet_soln_nodes, alpha_score, linker_scores = (
        extract_subnetwork(
            up_heats,
            down_heats,
            up_heats_diffused,
            down_heats_diffused,
            opts.size,
            opts.alpha,
            network,
            use_pcst=opts.pcst,
            network_file=opts.network,
        )
    )

    if not subnet_soln:
        report_file = os.path.join(output_folder, 'report.txt')
        with open(report_file, 'w') as report_fh:
            report_fh.write(
                'No linking subnetwork found at the requested threshold.\n'
            )
        return

    # Generate linker stats
    out_degrees = get_out_degrees(subnet_soln)
    out_file = os.path.join(output_folder, 'node.stats')
    sys.stderr.write(f'Writing network node stats to {out_file}\n')

    with open(out_file, 'w') as out:
        out.write('NODE\tCONNECTING\tMIN_HEAT\tOUT_DEGREE\n')
        node_types = {}

        for node in sorted(subnet_soln_nodes):
            out_deg = out_degrees.get(node, 0)
            linker_heat = linker_scores.get(node, 0.0)
            connecting = '0'

            if node in up_heats:
                node_types[node] = 1
            elif node in down_heats:
                node_types[node] = -1

            if node not in up_heats:
                if down_heats is not None and node not in down_heats:
                    connecting = '1'
                    node_types[node] = 0

            out.write(
                '\t'.join([node, connecting, str(linker_heat), str(out_deg)])
                + '\n'
            )

    # Write Cytoscape files
    write_na_file(
        os.path.join(output_folder, 'node_types.NA'), node_types, 'NodeTypes'
    )
    write_na_file(
        os.path.join(output_folder, 'heats.NA'), linker_scores, 'LinkerHeats'
    )

    # Write network
    tiedie_sif = os.path.join(output_folder, 'tiedie.sif')
    sys.stderr.write(f'Writing {tiedie_sif} result\n')
    write_network(subnet_soln, tiedie_sif)

    # Find consistent paths
    if not up_signs or not down_signs:
        sys.stderr.write(
            'Warning: missing +/- signs in upstream or downstream heat files; '
            'causal path filtering (tiedie.cn.sif) will be empty.\n'
        )
    find_consistent_paths(
        up_signs,
        down_signs,
        subnet_soln,
        output_folder,
        opts.depth,
        output=True,
    )

    # Write report and run cache-tiled chunked permutation test (O(N) peak RAM)
    report_file = os.path.join(output_folder, 'report.txt')
    with open(report_file, 'w') as report_fh:
        sys.stderr.write(
            f'Writing Report to {report_file} :compactness analysis\n'
        )
        score = score_subnet(subnet_soln_nodes, up_heats, down_heats, report_fh)
        report_fh.write(f'Compactness Score:{score}\n')

        sys.stderr.write('Running permutation tests...\n')
        node_order = diffuser.node_order
        degree_mode = 'out' if opts.pagerank else 'undirected'
        perObj = NetBalancedPermuter(
            network, up_heats, seed=opts.seed, degree_mode=degree_mode
        )
        permuted_scores = []
        if opts.permute > 0:
            h_down_arr = np.fromiter(
                (float(down_heats_diffused.get(n, 0.0)) for n in node_order),
                dtype=np.float64,
                count=len(node_order),
            )
            down_mask = np.fromiter(
                (n in down_heats for n in node_order),
                dtype=bool,
                count=len(node_order),
            )
            chunk_size = 128
            for start in range(0, opts.permute, chunk_size):
                cur_n = min(chunk_size, opts.permute - start)
                V_chunk, mask_chunk = perObj.permute_matrix(
                    cur_n, node_order=node_order
                )
                H_chunk = diffuser.diffuse_batch(V_chunk, reverse=False)
                if opts.alpha is not None:
                    chunk_scores = _score_batch_at_cutoff(
                        H_chunk,
                        h_down_arr,
                        mask_chunk,
                        down_mask,
                        float(opts.alpha),
                    )
                else:
                    _cutoffs, chunk_scores = find_linker_cutoff_batch(
                        H_chunk, h_down_arr, mask_chunk, down_mask, opts.size
                    )
                permuted_scores.extend(float(v) for v in chunk_scores)

        with open(os.path.join(output_folder, 'score.txt'), 'w') as sig_fh:
            sig_fh.write(f'{alpha_score}\n')

        sorted_perm = sorted(permuted_scores, reverse=True)
        with open(
            os.path.join(output_folder, 'permuted_scores.txt'), 'w'
        ) as sig_fh:
            for val in sorted_perm:
                sig_fh.write(f'{val}\n')

        no_gte = sum(1 for val in sorted_perm if val >= alpha_score)
        pval = (no_gte + 1.0) / (opts.permute + 1.0)
        sys.stderr.write(
            f'Writing Report to {report_file} :empirical p-value...\n'
        )
        report_fh.write(
            f'P-value: {pval} (with {opts.permute} random permutations)\n'
        )


if __name__ == '__main__':
    main()
