// Ported from GATK 4.6.2.0 AdaptiveChainPruner.java and ChainPruner.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `AdaptiveChainPruner` (`--adaptive-pruning`, which `--flow-mode ADVANCED` sets):
//! `ChainPruner.pruneLowWeightChains` with the adaptive rule.
//!
//! The graph is split into maximal linear chains ([`find_all_chains`]). Each chain gets a left
//! and a right log odds of being real (`Mutect2Engine.logLikelihoodRatio` of the chain's first
//! edge against the other edges leaving its first vertex, and of its last edge against the other
//! edges entering its last vertex; 0.0 at a source or a sink), from `getMultiplicity()`. Good
//! chains are grown from seeds through a priority queue: the max-weight chain, and the chains at
//! vertices with more than 2 seedable chain ends (both sides at the seeding threshold); from each
//! good chain, the chains with good log odds at its two vertices. Growth stops after
//! `maxUnprunedVariants` variants (a good chain leaving a vertex that already has one). The
//! chains not grown are the likely errors. This runs twice: with the initial error rate, then
//! with the error rate the first pass measured (the last-edge multiplicities of its error chains
//! over all the chains' multiplicities). The second pass's error chains without a reference edge
//! are removed, then the orphaned vertices.
//!
//! **Divergence.** GATK keys the seedable vertices by a Guava `ArrayListMultimap`, a hash map on
//! the vertex's identity hash, so the seeds enter the queue in an order that changes from JVM run
//! to JVM run. While growth stays under the variant cap the good chains are the closure of the
//! seeds whatever that order, and the result is fixed. At the cap, chains that compare equal in
//! the queue (same log odds, first-vertex sequence and bases: duplicate vertices of a non-unique
//! kmer) are polled in heap order, which follows the seeding order. rgatk seeds in vertex creation
//! order, so its own output is fixed, and reports that case in
//! [`PruneOutcome::tied_at_cut_off`] (the flow-mode design's documented divergence).

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::Arc;

use rgatk_java::jcompare::double_compare;
use rgatk_java::priority_queue::{stream_max_by, JavaPriorityQueue};

use super::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use super::chain_pruner::{find_all_chains, PrunableGraph};
use super::digraph::VertexId;
use super::kbest::bases_cmp;
use super::path::Path;
use crate::error::HcError;
use crate::gatk_math::log_likelihood_ratio;

/// `AssemblyBasedCallerArgumentCollection`'s `--adaptive-pruning-initial-error-rate` default.
pub const DEFAULT_INITIAL_ERROR_RATE: f64 = 0.001;
/// `--pruning-seeding-lod-threshold` default (`ln 10^4`).
pub const DEFAULT_SEEDING_LOG_ODDS_THRESHOLD: f64 = 9.210340371976184;
/// `--max-unpruned-variants` default.
pub const DEFAULT_MAX_UNPRUNED_VARIANTS: usize = 100;

/// `new AdaptiveChainPruner<>(initialErrorProbability, logOddsThreshold,
/// seedingLogOddsThreshold, maxUnprunedVariants)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AdaptivePruning {
    /// The error rate of the first pass.
    pub initial_error_rate: f64,
    /// `--pruning-lod-threshold`: the log odds that make a chain end good.
    pub log_odds_threshold: f64,
    /// The log odds both ends of a seedable chain need.
    pub seeding_log_odds_threshold: f64,
    /// Growth stops past this many variants.
    pub max_unpruned_variants: usize,
}

impl AdaptivePruning {
    /// HaplotypeCaller's pruner under `--adaptive-pruning` with `--pruning-lod-threshold` `lod`:
    /// the other three at GATK's defaults (the mode does not set them).
    pub const fn with_lod(lod: f64) -> Self {
        AdaptivePruning {
            initial_error_rate: DEFAULT_INITIAL_ERROR_RATE,
            log_odds_threshold: lod,
            seeding_log_odds_threshold: DEFAULT_SEEDING_LOG_ODDS_THRESHOLD,
            max_unpruned_variants: DEFAULT_MAX_UNPRUNED_VARIANTS,
        }
    }
}

/// What a pruning did beyond the graph, over its two passes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PruneOutcome {
    /// A pass stopped growing at the variant cap.
    pub cut_off: bool,
    /// A pass stopped at the cap while two distinct chains, polled or still queued, compared
    /// equal under the queue's order: the case where GATK's result depends on its identity
    /// hashes (see the module notes).
    pub tied_at_cut_off: bool,
}

/// A queue entry's sort keys: the log odds the chain was queued with, its first vertex's
/// sequence and its bases (`Path.getBases`).
#[derive(Debug, Clone, Copy)]
pub struct ChainKey<'a> {
    pub score: f64,
    pub first_vertex_sequence: &'a [u8],
    pub bases: &'a [u8],
}

/// The queue's comparator (AdaptiveChainPruner.java:79-82): `Double.compare` on the negated
/// scores (higher first; a 0.0 score, negated to −0.0, before a −0.0 one), then
/// `BASES_COMPARATOR` on the first vertices' sequences, then on the chains' bases.
pub fn chain_queue_cmp(a: &ChainKey<'_>, b: &ChainKey<'_>) -> Ordering {
    double_compare(-a.score, -b.score)
        .then_with(|| bases_cmp(a.first_vertex_sequence, b.first_vertex_sequence))
        .then_with(|| bases_cmp(a.bases, b.bases))
}

/// `pruneLowWeightChains` with the adaptive rule: removes the edges of every chain
/// [`AdaptivePruning`] finds to be a likely error and has no reference edge, then the singleton
/// orphans. Errors: those of `logLikelihoodRatio` (an error rate that is no probability).
pub fn prune_adaptive<G: PrunableGraph>(
    graph: &mut G,
    p: &AdaptivePruning,
) -> Result<PruneOutcome, HcError> {
    let chains = find_all_chains(graph);
    let (to_remove, outcome) = chains_to_remove(graph.base_graph(), &chains, p)?;
    for i in to_remove {
        graph.prune_edges(chains[i].edges());
    }
    graph.prune_orphans();
    Ok(outcome)
}

/// A chain's facts that both passes read.
struct ChainInfo {
    first: VertexId,
    last: VertexId,
    first_edge_ref: bool,
    any_ref: bool,
    /// The largest edge multiplicity (`getMaxWeightChain`'s first key).
    max_multiplicity: i32,
    /// `Path.length()`: the number of edges.
    length: usize,
    /// The sum of its edges' multiplicities.
    multiplicity_sum: i32,
    first_multiplicity: i32,
    last_multiplicity: i32,
    /// `isSource(firstVertex)` / `isSink(lastVertex)`.
    first_is_source: bool,
    last_is_sink: bool,
    /// The multiplicities of the first vertex's outgoing edges and the last vertex's incoming
    /// ones (`MathUtils.sumIntFunction`).
    left_total: i32,
    right_total: i32,
}

fn chain_info<V: GraphVertex, E: GraphEdge>(g: &BaseGraph<V, E>, chain: &Path) -> ChainInfo {
    let edges = chain.edges();
    let first = chain.first_vertex(g);
    let last = chain.last_vertex();
    let mult = |e| g.edge(e).multiplicity();
    let sum = |es: &[_]| es.iter().fold(0i32, |s, &e| s.wrapping_add(mult(e)));
    ChainInfo {
        first,
        last,
        first_edge_ref: g.edge(edges[0]).is_ref(),
        any_ref: edges.iter().any(|&e| g.edge(e).is_ref()),
        max_multiplicity: edges.iter().map(|&e| mult(e)).max().unwrap_or(0),
        length: edges.len(),
        multiplicity_sum: sum(edges),
        first_multiplicity: mult(edges[0]),
        last_multiplicity: mult(*edges.last().expect("a chain has an edge")),
        first_is_source: g.is_source(first),
        last_is_sink: g.is_sink(last),
        left_total: sum(g.outgoing(first)),
        right_total: sum(g.incoming(last)),
    }
}

/// `chainsToRemove`: the indexes of the chains to remove, in chain order, and the outcome.
fn chains_to_remove<V: GraphVertex, E: GraphEdge>(
    g: &BaseGraph<V, E>,
    chains: &[Path],
    p: &AdaptivePruning,
) -> Result<(Vec<usize>, PruneOutcome), HcError> {
    if chains.is_empty() {
        return Ok((Vec::new(), PruneOutcome::default()));
    }
    let info: Vec<ChainInfo> = chains.iter().map(|c| chain_info(g, c)).collect();
    let keys: Arc<Vec<(Vec<u8>, Vec<u8>)>> = Arc::new(
        chains
            .iter()
            .zip(&info)
            .map(|(c, i)| (g.vertex(i.first).sequence().to_vec(), c.bases(g)))
            .collect(),
    );

    let (probable_errors, first) = likely_error_chains(&info, &keys, p, p.initial_error_rate)?;
    let error_count = probable_errors
        .iter()
        .fold(0i32, |s, &i| s.wrapping_add(info[i].last_multiplicity));
    let total_bases = info
        .iter()
        .fold(0i32, |s, c| s.wrapping_add(c.multiplicity_sum));
    let error_rate = f64::from(error_count) / f64::from(total_bases);

    let (errors, second) = likely_error_chains(&info, &keys, p, error_rate)?;
    let to_remove = errors.into_iter().filter(|&i| !info[i].any_ref).collect();
    Ok((
        to_remove,
        PruneOutcome {
            cut_off: first.cut_off || second.cut_off,
            tied_at_cut_off: first.tied_at_cut_off || second.tied_at_cut_off,
        },
    ))
}

/// A queue entry: the chain's index and its score.
type Entry = (usize, f64);

/// `likelyErrorChains(chains, graph, errorRate)` (AdaptiveChainPruner.java:48-133): the chains
/// not grown into the good set, in chain order.
fn likely_error_chains(
    info: &[ChainInfo],
    keys: &Arc<Vec<(Vec<u8>, Vec<u8>)>>,
    p: &AdaptivePruning,
    error_rate: f64,
) -> Result<(Vec<usize>, PruneOutcome), HcError> {
    // chainLogOdds: (left, right) per chain, in chain order
    let mut odds = Vec::with_capacity(info.len());
    for c in info {
        let left = if c.first_is_source {
            0.0
        } else {
            log_likelihood_ratio(
                c.left_total.wrapping_sub(c.first_multiplicity),
                c.first_multiplicity,
                error_rate,
            )?
        };
        let right = if c.last_is_sink {
            0.0
        } else {
            log_likelihood_ratio(
                c.right_total.wrapping_sub(c.last_multiplicity),
                c.last_multiplicity,
                error_rate,
            )?
        };
        odds.push((left, right));
    }

    // the vertex -> chains multimaps (lookups only), and the seedable vertices in creation order
    let mut good_incoming: HashMap<VertexId, Vec<usize>> = HashMap::new();
    let mut good_outgoing: HashMap<VertexId, Vec<usize>> = HashMap::new();
    let mut seedable: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, c) in info.iter().enumerate() {
        let (left, right) = odds[i];
        if right >= p.log_odds_threshold || c.first_edge_ref {
            good_incoming.entry(c.last).or_default().push(i);
        }
        if left >= p.log_odds_threshold || c.first_edge_ref {
            good_outgoing.entry(c.first).or_default().push(i);
        }
        if right >= p.seeding_log_odds_threshold && left >= p.seeding_log_odds_threshold {
            *seedable.entry(c.first).or_default() += 1;
            *seedable.entry(c.last).or_default() += 1;
        }
    }

    let queue_keys = Arc::clone(keys);
    let mut queue: JavaPriorityQueue<Entry> =
        JavaPriorityQueue::new(move |a: &Entry, b: &Entry| entry_cmp(&queue_keys, a, b));
    // every entry ever queued, for the tie check at the cut-off
    let mut queued: Vec<Entry> = Vec::new();
    let mut add = |queue: &mut JavaPriorityQueue<Entry>, e: Entry| {
        queued.push(e);
        queue.add(e);
    };
    let enqueue_around = |queue: &mut JavaPriorityQueue<Entry>,
                          add: &mut dyn FnMut(&mut JavaPriorityQueue<Entry>, Entry),
                          v: VertexId| {
        for &c in good_outgoing.get(&v).map_or(&[][..], Vec::as_slice) {
            add(queue, (c, odds[c].0));
        }
        for &c in good_incoming.get(&v).map_or(&[][..], Vec::as_slice) {
            add(queue, (c, odds[c].1));
        }
    };

    // seeds: the max-weight chain, then the vertices with more than 2 seedable chain ends
    let max_weight = max_weight_chain(info, keys);
    add(&mut queue, (max_weight, f64::INFINITY));
    let mut processed: HashSet<VertexId> = HashSet::new();
    for (&v, &n) in &seedable {
        if n > 2 {
            enqueue_around(&mut queue, &mut add, v);
            processed.insert(v);
        }
    }

    // growth
    let mut good = vec![false; info.len()];
    let mut with_outgoing_good: HashSet<VertexId> = HashSet::new();
    let mut variant_count = 0usize;
    while variant_count <= p.max_unpruned_variants {
        let Some((c, _)) = queue.poll() else {
            break;
        };
        if good[c] {
            continue;
        }
        good[c] = true;
        let new_variant = !with_outgoing_good.insert(info[c].first);
        if new_variant {
            variant_count += 1;
        }
        if new_variant && variant_count > p.max_unpruned_variants {
            continue;
        }
        for v in [info[c].first, info[c].last] {
            if processed.insert(v) {
                enqueue_around(&mut queue, &mut add, v);
            }
        }
    }

    let cut_off = variant_count > p.max_unpruned_variants;
    let tied_at_cut_off = cut_off && has_tied_chains(keys, &mut queued);
    let errors = (0..info.len()).filter(|&i| !good[i]).collect();
    Ok((
        errors,
        PruneOutcome {
            cut_off,
            tied_at_cut_off,
        },
    ))
}

fn entry_cmp(keys: &[(Vec<u8>, Vec<u8>)], a: &Entry, b: &Entry) -> Ordering {
    let key = |e: &Entry| ChainKey {
        score: e.1,
        first_vertex_sequence: &keys[e.0].0,
        bases: &keys[e.0].1,
    };
    chain_queue_cmp(&key(a), &key(b))
}

/// Whether two entries of distinct chains compare equal under the queue's order.
fn has_tied_chains(keys: &[(Vec<u8>, Vec<u8>)], entries: &mut [Entry]) -> bool {
    entries.sort_by(|a, b| entry_cmp(keys, a, b));
    entries
        .windows(2)
        .any(|w| w[0].0 != w[1].0 && entry_cmp(keys, &w[0], &w[1]) == Ordering::Equal)
}

/// `getMaxWeightChain`: `Stream.max` over the chains in order by their largest edge
/// multiplicity, then their length, then their first vertex's sequence (`BASES_COMPARATOR`).
fn max_weight_chain(info: &[ChainInfo], keys: &[(Vec<u8>, Vec<u8>)]) -> usize {
    let indexes: Vec<usize> = (0..info.len()).collect();
    *stream_max_by(&indexes, |&a, &b| {
        info[a]
            .max_multiplicity
            .cmp(&info[b].max_multiplicity)
            .then_with(|| info[a].length.cmp(&info[b].length))
            .then_with(|| bases_cmp(&keys[a].0, &keys[b].0))
    })
    .expect("at least one chain")
}
