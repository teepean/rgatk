//! A directed graph that iterates exactly as jgrapht 1.1.0's `DefaultDirectedGraph` does when
//! GATK 4.6.2.0 subclasses it (`BaseGraph`): GATK's assembly picks haplotypes by walking
//! `vertexSet()`, `edgeSet()`, `outgoingEdgesOf` and `incomingEdgesOf` in their iteration order.
//!
//! Clean-room: written from black-box jshell experiments against the jgrapht 1.1.0 bundled in
//! the GATK 4.6.2.0 jar (`scripts/oracle/hc-jgrapht-fixtures.jsh`,
//! whose 20,000 random add/remove/re-add/clone sequences `tests/digraph.rs` replays). No jgrapht
//! source was read. The measured rules:
//!
//! 1. `vertexSet()` and `edgeSet()` iterate in insertion order. Removing an element keeps the
//!    relative order of the rest; adding again (even the same Java object) appends it at the end.
//! 2. `outgoingEdgesOf(v)` / `incomingEdgesOf(v)` iterate in the order the edges were added to
//!    `v`, with the same removal and re-add rules.
//! 3. No parallel edges: `addEdge(u, v, e)` when an edge `u -> v` exists returns `false` and
//!    changes nothing. Self-loops are allowed and count once in both the in- and out-degree.
//! 4. `removeVertex(v)` removes every edge touching `v` first. Because removals preserve the
//!    order of what remains, removing a set of vertices or edges gives the same graph whatever
//!    order they are removed in (GATK removes `HashSet`s of identity-hashed vertices).
//! 5. `clone()` keeps the vertex, edge and per-vertex edge orders. (Java's clone shares the edge
//!    objects with the original; this clone copies them, which is indistinguishable as long as
//!    no edge is mutated through one graph and read through the other, which GATK never does
//!    in normal mode: k-best and `simplifyGraph`'s `prevGraph` only read.)
//! 6. `CycleDetector.detectCycles()` is true iff a directed cycle exists; a self-loop is one.
//!
//! Vertices and edges are named by [`VertexId`] / [`EdgeId`] handles, never reused, which play
//! the part of GATK's identity-equal vertex and edge objects (`SeqVertex`, `MultiDeBruijnVertex`
//! and `BaseEdge` compare by identity in normal mode). A re-added vertex gets a fresh id, which
//! is ordered last, as jgrapht orders the re-added object.

const NIL: u32 = u32::MAX;

/// A vertex handle: identity of a vertex for the lifetime of its graph (and its clones).
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
pub struct VertexId(u32);

/// An edge handle: identity of an edge for the lifetime of its graph (and its clones).
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
pub struct EdgeId(u32);

impl VertexId {
    /// The slot index (dense from 0 in creation order; useful for side tables).
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

impl EdgeId {
    /// The slot index (dense from 0 in creation order; useful for side tables).
    pub fn index(self) -> usize {
        self.0 as usize
    }
}

/// An insertion-ordered doubly linked list over slot indices.
#[derive(Clone, Debug)]
struct Order {
    head: u32,
    tail: u32,
    len: usize,
    /// (prev, next) per slot; meaningful only for live slots.
    links: Vec<(u32, u32)>,
}

impl Order {
    fn new() -> Self {
        Order {
            head: NIL,
            tail: NIL,
            len: 0,
            links: Vec::new(),
        }
    }

    /// Appends the new slot `i == links.len()`.
    fn push(&mut self, i: u32) {
        debug_assert_eq!(i as usize, self.links.len());
        self.links.push((self.tail, NIL));
        if self.tail == NIL {
            self.head = i;
        } else {
            self.links[self.tail as usize].1 = i;
        }
        self.tail = i;
        self.len += 1;
    }

    fn unlink(&mut self, i: u32) {
        let (prev, next) = self.links[i as usize];
        if prev == NIL {
            self.head = next;
        } else {
            self.links[prev as usize].1 = next;
        }
        if next == NIL {
            self.tail = prev;
        } else {
            self.links[next as usize].0 = prev;
        }
        self.links[i as usize] = (NIL, NIL);
        self.len -= 1;
    }
}

#[derive(Clone, Debug)]
struct VertexSlot<V> {
    data: Option<V>,
    outgoing: Vec<EdgeId>,
    incoming: Vec<EdgeId>,
}

#[derive(Clone, Debug)]
struct EdgeSlot<E> {
    data: Option<E>,
    source: VertexId,
    target: VertexId,
}

/// jgrapht 1.1.0 `DefaultDirectedGraph<V, E>` as GATK uses it (see the module docs for the
/// ordering rules). Accessors taking a handle of a removed vertex or edge panic, as jgrapht
/// throws `IllegalArgumentException` for a vertex not in the graph; `contains_*`, `remove_*`
/// and `add_edge`'s refusal follow jgrapht's boolean / `null` results instead.
#[derive(Clone, Debug)]
pub struct DiGraph<V, E> {
    vertices: Vec<VertexSlot<V>>,
    edges: Vec<EdgeSlot<E>>,
    vertex_order: Order,
    edge_order: Order,
}

impl<V, E> Default for DiGraph<V, E> {
    fn default() -> Self {
        Self::new()
    }
}

/// Iterator over live vertices in `vertexSet()` order.
#[derive(Clone)]
pub struct Vertices<'a> {
    order: &'a Order,
    next: u32,
    left: usize,
}

impl Iterator for Vertices<'_> {
    type Item = VertexId;
    fn next(&mut self) -> Option<VertexId> {
        if self.next == NIL {
            return None;
        }
        let i = self.next;
        self.next = self.order.links[i as usize].1;
        self.left -= 1;
        Some(VertexId(i))
    }
    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.left, Some(self.left))
    }
}

impl ExactSizeIterator for Vertices<'_> {}

/// Iterator over live edges in `edgeSet()` order.
#[derive(Clone)]
pub struct Edges<'a> {
    order: &'a Order,
    next: u32,
    left: usize,
}

impl Iterator for Edges<'_> {
    type Item = EdgeId;
    fn next(&mut self) -> Option<EdgeId> {
        if self.next == NIL {
            return None;
        }
        let i = self.next;
        self.next = self.order.links[i as usize].1;
        self.left -= 1;
        Some(EdgeId(i))
    }
    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.left, Some(self.left))
    }
}

impl ExactSizeIterator for Edges<'_> {}

fn remove_one(list: &mut Vec<EdgeId>, e: EdgeId) {
    let pos = list
        .iter()
        .position(|&x| x == e)
        .expect("edge missing from its vertex's edge list");
    list.remove(pos);
}

impl<V, E> DiGraph<V, E> {
    pub fn new() -> Self {
        DiGraph {
            vertices: Vec::new(),
            edges: Vec::new(),
            vertex_order: Order::new(),
            edge_order: Order::new(),
        }
    }

    /// `vertexSet().size()`.
    pub fn vertex_count(&self) -> usize {
        self.vertex_order.len
    }

    /// `edgeSet().size()`.
    pub fn edge_count(&self) -> usize {
        self.edge_order.len
    }

    /// One past the largest [`VertexId::index`] ever handed out: the size of a side table
    /// indexed by vertex.
    pub fn vertex_index_bound(&self) -> usize {
        self.vertices.len()
    }

    /// One past the largest [`EdgeId::index`] ever handed out: the size of a side table
    /// indexed by edge.
    pub fn edge_index_bound(&self) -> usize {
        self.edges.len()
    }

    /// `addVertex`: appends a new vertex (last in `vertexSet()` order).
    pub fn add_vertex(&mut self, data: V) -> VertexId {
        let i = u32::try_from(self.vertices.len()).expect("too many vertices");
        assert!(i != NIL, "too many vertices");
        self.vertices.push(VertexSlot {
            data: Some(data),
            outgoing: Vec::new(),
            incoming: Vec::new(),
        });
        self.vertex_order.push(i);
        VertexId(i)
    }

    /// `addEdge(source, target, e)`: `None` (and `e` dropped) when an edge `source -> target`
    /// already exists. Panics if either vertex is not in the graph.
    pub fn add_edge(&mut self, source: VertexId, target: VertexId, data: E) -> Option<EdgeId> {
        assert!(
            self.contains_vertex(source),
            "no such vertex in graph: {source:?}"
        );
        assert!(
            self.contains_vertex(target),
            "no such vertex in graph: {target:?}"
        );
        if self.get_edge(source, target).is_some() {
            return None;
        }
        let i = u32::try_from(self.edges.len()).expect("too many edges");
        assert!(i != NIL, "too many edges");
        let e = EdgeId(i);
        self.edges.push(EdgeSlot {
            data: Some(data),
            source,
            target,
        });
        self.edge_order.push(i);
        self.vertices[source.index()].outgoing.push(e);
        self.vertices[target.index()].incoming.push(e);
        Some(e)
    }

    /// `removeEdge(e)`: the edge's data, or `None` if it is not in the graph.
    pub fn remove_edge(&mut self, e: EdgeId) -> Option<E> {
        let slot = self.edges.get_mut(e.index())?;
        let data = slot.data.take()?;
        let (s, t) = (slot.source, slot.target);
        remove_one(&mut self.vertices[s.index()].outgoing, e);
        remove_one(&mut self.vertices[t.index()].incoming, e);
        self.edge_order.unlink(e.0);
        Some(data)
    }

    /// `removeEdge(source, target)`: the removed edge, or `None` if there is none.
    pub fn remove_edge_between(
        &mut self,
        source: VertexId,
        target: VertexId,
    ) -> Option<(EdgeId, E)> {
        if !self.contains_vertex(source) || !self.contains_vertex(target) {
            return None;
        }
        let e = self.get_edge(source, target)?;
        self.remove_edge(e).map(|d| (e, d))
    }

    /// `removeVertex(v)`: removes the vertex and every edge touching it; `None` if absent.
    pub fn remove_vertex(&mut self, v: VertexId) -> Option<V> {
        if !self.contains_vertex(v) {
            return None;
        }
        let touching: Vec<EdgeId> = {
            let slot = &self.vertices[v.index()];
            slot.incoming
                .iter()
                .chain(&slot.outgoing)
                .copied()
                .collect()
        };
        for e in touching {
            self.remove_edge(e); // a self-loop is listed twice; the second call is a no-op
        }
        let slot = &mut self.vertices[v.index()];
        let data = slot.data.take();
        slot.outgoing = Vec::new();
        slot.incoming = Vec::new();
        self.vertex_order.unlink(v.0);
        data
    }

    /// `removeAllVertices(collection)`: true if any vertex was removed.
    pub fn remove_all_vertices(&mut self, vs: impl IntoIterator<Item = VertexId>) -> bool {
        let mut changed = false;
        for v in vs {
            changed |= self.remove_vertex(v).is_some();
        }
        changed
    }

    /// `removeAllEdges(collection)`: true if any edge was removed.
    pub fn remove_all_edges(&mut self, es: impl IntoIterator<Item = EdgeId>) -> bool {
        let mut changed = false;
        for e in es {
            changed |= self.remove_edge(e).is_some();
        }
        changed
    }

    pub fn contains_vertex(&self, v: VertexId) -> bool {
        self.vertices
            .get(v.index())
            .is_some_and(|s| s.data.is_some())
    }

    pub fn contains_edge(&self, e: EdgeId) -> bool {
        self.edges.get(e.index()).is_some_and(|s| s.data.is_some())
    }

    fn vslot(&self, v: VertexId) -> &VertexSlot<V> {
        let slot = &self.vertices[v.index()];
        assert!(slot.data.is_some(), "no such vertex in graph: {v:?}");
        slot
    }

    fn eslot(&self, e: EdgeId) -> &EdgeSlot<E> {
        let slot = &self.edges[e.index()];
        assert!(slot.data.is_some(), "no such edge in graph: {e:?}");
        slot
    }

    pub fn vertex(&self, v: VertexId) -> &V {
        self.vslot(v).data.as_ref().unwrap()
    }

    pub fn vertex_mut(&mut self, v: VertexId) -> &mut V {
        self.vertices[v.index()]
            .data
            .as_mut()
            .unwrap_or_else(|| panic!("no such vertex in graph: {v:?}"))
    }

    pub fn edge(&self, e: EdgeId) -> &E {
        self.eslot(e).data.as_ref().unwrap()
    }

    pub fn edge_mut(&mut self, e: EdgeId) -> &mut E {
        self.edges[e.index()]
            .data
            .as_mut()
            .unwrap_or_else(|| panic!("no such edge in graph: {e:?}"))
    }

    /// `getEdgeSource(e)`.
    pub fn edge_source(&self, e: EdgeId) -> VertexId {
        self.eslot(e).source
    }

    /// `getEdgeTarget(e)`.
    pub fn edge_target(&self, e: EdgeId) -> VertexId {
        self.eslot(e).target
    }

    /// `getEdge(source, target)`: the edge `source -> target`, if any.
    pub fn get_edge(&self, source: VertexId, target: VertexId) -> Option<EdgeId> {
        self.vslot(source)
            .outgoing
            .iter()
            .copied()
            .find(|&e| self.edges[e.index()].target == target)
    }

    /// `containsEdge(source, target)`.
    pub fn contains_edge_between(&self, source: VertexId, target: VertexId) -> bool {
        self.get_edge(source, target).is_some()
    }

    /// `vertexSet()` in its iteration order.
    pub fn vertices(&self) -> Vertices<'_> {
        Vertices {
            order: &self.vertex_order,
            next: self.vertex_order.head,
            left: self.vertex_order.len,
        }
    }

    /// `edgeSet()` in its iteration order.
    pub fn edges(&self) -> Edges<'_> {
        Edges {
            order: &self.edge_order,
            next: self.edge_order.head,
            left: self.edge_order.len,
        }
    }

    /// `outgoingEdgesOf(v)` in its iteration order.
    pub fn outgoing(&self, v: VertexId) -> &[EdgeId] {
        &self.vslot(v).outgoing
    }

    /// `incomingEdgesOf(v)` in its iteration order.
    pub fn incoming(&self, v: VertexId) -> &[EdgeId] {
        &self.vslot(v).incoming
    }

    /// `outDegreeOf(v)`.
    pub fn out_degree(&self, v: VertexId) -> usize {
        self.vslot(v).outgoing.len()
    }

    /// `inDegreeOf(v)`.
    pub fn in_degree(&self, v: VertexId) -> usize {
        self.vslot(v).incoming.len()
    }

    /// `new CycleDetector<>(graph).detectCycles()`: whether any directed cycle (a self-loop
    /// included) exists. Iterative three-colour depth-first search.
    pub fn has_cycles(&self) -> bool {
        const WHITE: u8 = 0;
        const GREY: u8 = 1;
        const BLACK: u8 = 2;
        let mut colour = vec![WHITE; self.vertices.len()];
        let mut stack: Vec<(VertexId, usize)> = Vec::new();
        for root in self.vertices() {
            if colour[root.index()] != WHITE {
                continue;
            }
            colour[root.index()] = GREY;
            stack.push((root, 0));
            while let Some(&mut (v, ref mut next)) = stack.last_mut() {
                let out = &self.vertices[v.index()].outgoing;
                if *next < out.len() {
                    let w = self.edges[out[*next].index()].target;
                    *next += 1;
                    match colour[w.index()] {
                        GREY => return true,
                        WHITE => {
                            colour[w.index()] = GREY;
                            stack.push((w, 0));
                        }
                        _ => {}
                    }
                } else {
                    colour[v.index()] = BLACK;
                    stack.pop();
                }
            }
        }
        false
    }
}
