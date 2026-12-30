//! Which parts an annotation is on and which datum a letter means: one
//! rule, from the document alone, that the reader settles a file by and
//! the writer writes by. It depends on the sets of faces only, never on
//! the order a file numbers or lists them in.
//!
//! An annotation's parts are all the parts holding any of its faces or
//! edges, a face several parts hold counting for each. A datum is on one
//! part, AP242 identifying it by letter and product (`DATUM.ur1`); see
//! [`datum_keys`] for which. A letter resolves to the datum of that
//! letter on exactly one of the annotation's parts; where none of them
//! holds one, to the document's only datum of the letter; where two or
//! more do, to none.

use ogeom_core::FastMap;
use ogeom_doc::{Document, Pmi, ProductKind};
use ogeom_topo::{ShapeType, TShapeId};

/// The parts of a document, by their products' index, and the topology
/// each holds.
pub(super) struct Parts {
    /// Each face and edge, with every part holding it.
    held: FastMap<TShapeId, Vec<usize>>,
    /// Each product's place by name: products of one name share it.
    rank: Vec<usize>,
    names: Vec<String>,
    /// The parts, by name and then the document's order.
    parts: Vec<usize>,
}

impl Parts {
    /// The parts of `document` and the faces and edges each part's bodies
    /// hold, as the writer writes them.
    pub(super) fn of(document: &Document) -> Self {
        let products: Vec<_> = document.products().collect();
        let names: Vec<String> = products.iter().map(|(_, p)| p.name.clone()).collect();
        let mut sorted = names.clone();
        sorted.sort_unstable();
        sorted.dedup();
        let rank: Vec<usize> = names
            .iter()
            .map(|name| sorted.binary_search(name).unwrap_or(0))
            .collect();
        let mut held: FastMap<TShapeId, Vec<usize>> = FastMap::default();
        let mut parts = Vec::new();
        for (at, (id, product)) in products.iter().enumerate() {
            let ProductKind::Part { shape } = &product.kind else {
                continue;
            };
            parts.push(at);
            let bodies = if document.construction_of(*id).next().is_none() {
                crate::bodies::bodies_of(document.model(), shape, "STEP", false)
            } else {
                crate::bodies::bodies_within(document.model(), shape, "STEP", false)
            };
            let Ok(bodies) = bodies else { continue };
            for body in bodies
                .solids
                .iter()
                .chain(&bodies.shells)
                .chain(&bodies.faces)
            {
                for kind in [ShapeType::Face, ShapeType::Edge] {
                    let Ok(found) = ogeom_topo::explore_unique(document.model(), body, kind) else {
                        continue;
                    };
                    for shape in found {
                        let on = held.entry(shape.node()).or_default();
                        if on.last() != Some(&at) {
                            on.push(at);
                        }
                    }
                }
            }
        }
        parts.sort_by_key(|&p| (rank[p], p));
        Self {
            held,
            rank,
            names,
            parts,
        }
    }

    /// Whether a part holds `item`.
    pub(super) fn holds(&self, item: TShapeId) -> bool {
        self.held.contains_key(&item)
    }

    /// The parts holding any of `items`, each once, by name.
    pub(super) fn of_items(&self, items: &[TShapeId]) -> Vec<usize> {
        let mut out: Vec<usize> = items
            .iter()
            .filter_map(|item| self.held.get(item))
            .flatten()
            .copied()
            .collect();
        out.sort_unstable_by_key(|&p| (self.rank[p], p));
        out.dedup();
        out
    }

    /// The first of `parts` by name, the document's order among parts of
    /// one name.
    pub(super) fn first_of(&self, parts: &[usize]) -> Option<usize> {
        parts.iter().copied().min_by_key(|&p| (self.rank[p], p))
    }

    /// The first of `parts` by name, `Err` with the name where two parts
    /// share it.
    fn least_of(&self, parts: &[usize]) -> Result<Option<usize>, &str> {
        let Some(first) = self.first_of(parts) else {
            return Ok(None);
        };
        if parts
            .iter()
            .any(|&p| p != first && self.rank[p] == self.rank[first])
        {
            return Err(&self.names[first]);
        }
        Ok(Some(first))
    }

    /// The document's first part by name; where it holds none, its first
    /// product.
    pub(super) fn first(&self) -> Option<usize> {
        self.parts
            .first()
            .copied()
            .or_else(|| (0..self.rank.len()).min_by_key(|&p| (self.rank[p], p)))
    }

    /// The name of product `at`.
    pub(super) fn name(&self, at: usize) -> &str {
        &self.names[at]
    }

    fn named(&self, parts: &[usize]) -> String {
        let names: Vec<String> = parts
            .iter()
            .map(|&p| format!("'{}'", self.name(p)))
            .collect();
        names.join(", ")
    }
}

/// The datums of a document keyed by letter and part, and the part each
/// is on.
pub(super) struct DatumKeys {
    /// The part of each datum, by its index; `None` for one on no part.
    pub(super) products: Vec<Option<usize>>,
    /// The datum each is one with: itself, or the first of its letter on
    /// the same faces, or on the same part alone.
    pub(super) one_with: Vec<usize>,
    /// Each datum on no part, by index, with why.
    pub(super) unplaced: Vec<(usize, String)>,
    by: FastMap<(String, usize), usize>,
    letters: FastMap<String, Vec<usize>>,
}

impl DatumKeys {
    /// The datum letter `label` resolves to for an annotation on `parts`.
    pub(super) fn resolve(&self, label: &str, parts: &[usize]) -> Option<usize> {
        resolve_in(&self.by, &self.letters, label, parts)
    }

    /// The datums reference `label` names for an annotation on `parts`:
    /// its datum, or each member's of a common datum (`A-B`) no datum is
    /// labelled; `None` where one does not resolve.
    pub(super) fn members(&self, label: &str, parts: &[usize]) -> Option<Vec<usize>> {
        members_in(&self.by, &self.letters, label, parts)
    }

    /// Why reference `label` resolves to none for an annotation on
    /// `parts`.
    pub(super) fn why_not(&self, label: &str, parts: &[usize]) -> String {
        let member = if self.letters.contains_key(label) {
            label
        } else {
            label
                .split('-')
                .find(|m| resolve_in(&self.by, &self.letters, m, parts).is_none())
                .unwrap_or(label)
        };
        let on = parts
            .iter()
            .filter(|&&p| self.by.contains_key(&(member.to_owned(), p)))
            .count();
        if on > 1 {
            format!("{on} of its parts state datum '{member}'")
        } else if self.letters.contains_key(member) {
            format!("none of its parts states datum '{member}', and several others do")
        } else {
            format!("no datum states '{member}'")
        }
    }
}

fn resolve_in(
    by: &FastMap<(String, usize), usize>,
    letters: &FastMap<String, Vec<usize>>,
    label: &str,
    parts: &[usize],
) -> Option<usize> {
    let mut on = parts
        .iter()
        .filter_map(|&p| by.get(&(label.to_owned(), p)).copied());
    match (on.next(), on.next()) {
        (Some(one), None) => Some(one),
        (None, _) => match letters.get(label).map(Vec::as_slice) {
            Some(&[only]) => Some(only),
            _ => None,
        },
        (Some(_), Some(_)) => None,
    }
}

fn members_in(
    by: &FastMap<(String, usize), usize>,
    letters: &FastMap<String, Vec<usize>>,
    label: &str,
    parts: &[usize],
) -> Option<Vec<usize>> {
    if letters.contains_key(label) {
        return resolve_in(by, letters, label, parts).map(|at| vec![at]);
    }
    label
        .split('-')
        .map(|member| resolve_in(by, letters, member, parts))
        .collect()
}

/// The datums of `pmi` keyed by letter and part.
///
/// Datums of one letter on the same faces are one datum, and so are those
/// whose faces lie on one part alone, the same part. The others of each
/// letter are placed together by [`place`], as `ogeom_doc::Datum` states.
///
/// A datum with no faces constrains nothing itself and takes the first
/// part by name of what it goes with: the members of its common datums,
/// joined through each other, that have faces; failing them, its targets;
/// failing those, the tolerances referencing it or its common datums;
/// failing those, the document's first part. Where two parts of what it
/// goes with share the first name, it is on none, and so is one whose
/// letter a datum with faces states: nothing says which part it is on.
pub(super) fn datum_keys(pmi: &Pmi, parts: &Parts) -> DatumKeys {
    let n = pmi.datums.len();
    let candidates: Vec<Vec<usize>> = pmi
        .datums
        .iter()
        .map(|d| parts.of_items(&d.items))
        .collect();
    let mut one_with: Vec<usize> = (0..n).collect();
    let mut same: FastMap<(&str, Vec<TShapeId>), usize> = FastMap::default();
    for (at, datum) in pmi.datums.iter().enumerate() {
        let mut faces = datum.items.clone();
        faces.sort_unstable();
        faces.dedup();
        one_with[at] = *same.entry((datum.label.as_str(), faces)).or_insert(at);
    }
    let mut letters: FastMap<&str, Vec<usize>> = FastMap::default();
    for (at, datum) in pmi.datums.iter().enumerate() {
        if one_with[at] == at {
            letters.entry(datum.label.as_str()).or_default().push(at);
        }
    }
    let mut placing = Placing {
        products: vec![None; n],
        one_with,
        unplaced: Vec::new(),
    };
    let mut faceless = Vec::new();
    for (letter, datums) in &letters {
        let faced: Vec<usize> = datums
            .iter()
            .copied()
            .filter(|&i| !candidates[i].is_empty())
            .collect();
        placing.letter(letter, &faced, &candidates, parts);
        for &i in datums.iter().filter(|&&i| candidates[i].is_empty()) {
            if faced.is_empty() {
                faceless.push(i);
            } else {
                placing.unplaced.push((
                    i,
                    "it names no face, and other datums state its letter, so the part it is \
                     on is not known"
                        .to_owned(),
                ));
            }
        }
    }
    if !faceless.is_empty() {
        placing.faceless(pmi, &faceless, parts);
    }
    // Each is one with a datum before it, so in index order the one it is
    // one with is settled first.
    let why: FastMap<usize, String> = placing.unplaced.iter().cloned().collect();
    for at in 0..n {
        let with = placing.one_with[placing.one_with[at]];
        placing.one_with[at] = with;
        if with != at {
            placing.products[at] = placing.products[with];
            if let Some(why) = why.get(&with) {
                placing.unplaced.push((at, why.clone()));
            }
        }
    }
    placing.unplaced.sort_unstable();
    let (by, letters) = tables(pmi, &placing.products, &placing.one_with);
    DatumKeys {
        products: placing.products,
        one_with: placing.one_with,
        unplaced: placing.unplaced,
        by,
        letters,
    }
}

/// The datums on a part, each counted once with those it is one with, by
/// letter and part and by letter.
#[allow(clippy::type_complexity)]
fn tables(
    pmi: &Pmi,
    products: &[Option<usize>],
    one_with: &[usize],
) -> (FastMap<(String, usize), usize>, FastMap<String, Vec<usize>>) {
    let mut by = FastMap::default();
    let mut letters: FastMap<String, Vec<usize>> = FastMap::default();
    for (at, datum) in pmi.datums.iter().enumerate() {
        if one_with[at] != at {
            continue;
        }
        if let Some(part) = products[at] {
            by.insert((datum.label.clone(), part), at);
            letters.entry(datum.label.clone()).or_default().push(at);
        }
    }
    (by, letters)
}

struct Placing {
    products: Vec<Option<usize>>,
    one_with: Vec<usize>,
    unplaced: Vec<(usize, String)>,
}

impl Placing {
    /// Place the datums `faced` of `letter`, each on one of its
    /// `candidates`, no two on one part, by [`place`].
    fn letter(&mut self, letter: &str, faced: &[usize], candidates: &[Vec<usize>], parts: &Parts) {
        // Datums on one part alone, the same part, are one datum.
        let mut alone: std::collections::BTreeMap<usize, usize> = Default::default();
        let mut placing = Vec::with_capacity(faced.len());
        for &i in faced {
            if let [part] = candidates[i].as_slice() {
                match alone.entry(*part) {
                    std::collections::btree_map::Entry::Occupied(first) => {
                        self.one_with[i] = *first.get();
                        continue;
                    }
                    std::collections::btree_map::Entry::Vacant(slot) => {
                        slot.insert(i);
                    }
                }
            }
            placing.push(i);
        }
        let sets: Vec<&[usize]> = placing.iter().map(|&i| candidates[i].as_slice()).collect();
        for (&i, placed) in placing.iter().zip(place(&sets, &parts.rank)) {
            match placed {
                Ok(part) => self.products[i] = Some(part),
                Err(out) => {
                    let why = match out {
                        Out::Taken => format!(
                            "its faces lie on {}, each of which another datum '{letter}' is on \
                             alone, and a part holds one datum per letter",
                            parts.named(&candidates[i])
                        ),
                        Out::TooFew(k, on) => format!(
                            "{k} datums '{letter}' lie on {}, which are too few to hold one \
                             each, and nothing tells which is left out",
                            parts.named(&on)
                        ),
                        Out::Same(k, on) => format!(
                            "{k} datums '{letter}' can each be on only the same parts, {}, and \
                             nothing tells which is on which",
                            parts.named(&on)
                        ),
                        Out::Name(part) => format!(
                            "it can be on two parts named '{}', and nothing tells which it is on",
                            parts.name(part)
                        ),
                        Out::Names => format!(
                            "other datums '{letter}' can be on other parts of the same names, \
                             and nothing tells which is on which"
                        ),
                    };
                    self.unplaced.push((i, why));
                }
            }
        }
    }

    /// Place the datums `faceless`, each the only one of its letter, by
    /// what they go with.
    fn faceless(&mut self, pmi: &Pmi, faceless: &[usize], parts: &Parts) {
        let n = pmi.datums.len();
        let (by, mut letters) = tables(pmi, &self.products, &self.one_with);
        for &i in faceless {
            letters.insert(pmi.datums[i].label.clone(), vec![i]);
        }
        // The common datums' members, joined.
        let mut group: Vec<usize> = (0..n).collect();
        fn root(group: &mut [usize], mut at: usize) -> usize {
            while group[at] != at {
                group[at] = group[group[at]];
                at = group[at];
            }
            at
        }
        let tolerance_parts: Vec<Vec<usize>> = pmi
            .tolerances
            .iter()
            .map(|t| parts.of_items(&t.items))
            .collect();
        let mut referenced: Vec<Vec<usize>> = Vec::with_capacity(pmi.tolerances.len());
        for (t, tolerance) in pmi.tolerances.iter().enumerate() {
            let mut datums = Vec::new();
            for reference in &tolerance.datums {
                let Some(members) =
                    members_in(&by, &letters, &reference.label, &tolerance_parts[t])
                else {
                    continue;
                };
                for pair in members.windows(2) {
                    let (a, b) = (root(&mut group, pair[0]), root(&mut group, pair[1]));
                    group[a.max(b)] = a.min(b);
                }
                datums.extend(members);
            }
            referenced.push(datums);
        }
        // What goes with each group, by the parts each is on: its members
        // with faces, its targets, and the tolerances referencing it.
        let mut mates: FastMap<usize, Vec<usize>> = FastMap::default();
        for i in 0..n {
            if let Some(part) = self.products[i]
                && self.one_with[i] == i
            {
                let r = root(&mut group, i);
                mates.entry(r).or_default().push(part);
            }
        }
        let mut targets: FastMap<usize, Vec<usize>> = FastMap::default();
        for target in &pmi.targets {
            let on = parts.of_items(&target.items);
            if let Some(datum) = resolve_in(&by, &letters, &target.datum, &on) {
                let r = root(&mut group, datum);
                targets.entry(r).or_default().extend(on);
            }
        }
        let mut tolerances: FastMap<usize, Vec<usize>> = FastMap::default();
        for (t, datums) in referenced.iter().enumerate() {
            let mut roots: Vec<usize> = datums.iter().map(|&d| root(&mut group, d)).collect();
            roots.sort_unstable();
            roots.dedup();
            for r in roots {
                tolerances
                    .entry(r)
                    .or_default()
                    .extend(tolerance_parts[t].iter().copied());
            }
        }
        for &i in faceless {
            let r = root(&mut group, i);
            let company = [&mates, &targets, &tolerances]
                .into_iter()
                .find_map(|on| on.get(&r).filter(|on| !on.is_empty()));
            let found = match company {
                Some(on) => parts.least_of(on),
                None => Ok(parts.first()),
            };
            match found {
                Ok(Some(part)) => self.products[i] = Some(part),
                Ok(None) => self
                    .unplaced
                    .push((i, "the document holds no product".to_owned())),
                Err(name) => self.unplaced.push((
                    i,
                    format!(
                        "it names no face, and what it goes with lies on two parts named \
                         '{name}', so nothing tells which it is on"
                    ),
                )),
            }
        }
    }
}

/// Why [`place`] puts a datum on no part.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Out {
    /// Each part its faces lie on holds a datum of its letter alone.
    Taken,
    /// It is one of so many datums on these parts, too few to hold one
    /// each.
    TooFew(usize, Vec<usize>),
    /// It is one of so many datums that can each be on these parts only.
    Same(usize, Vec<usize>),
    /// The first parts by name it can be on share this part's name.
    Name(usize),
    /// Other datums' parts have the same names as its own.
    Names,
}

const NONE: usize = usize::MAX;

/// The part each datum of one letter is on, given the parts its faces lie
/// on (`sets`, none empty, no two of one part alone) and each part's place
/// by name (`rank`). A part holds one datum of a letter. The result
/// depends on the sets and the names only, not on the order of either.
///
/// 1. A datum on one part alone is on it, and that part holds no other. A
///    datum whose parts all hold such datums is on none.
/// 2. Where the parts left are too few for the datums on them, each datum
///    that some placement of as many as can be placed leaves out is on
///    none, and the parts those datums could be on hold none of the
///    others.
/// 3. Each other datum can then be on the parts some placement of all of
///    them puts it on. A datum left one such part is on it.
/// 4. Datums left the same parts, two or more of them, are on none:
///    nothing tells which is on which. They still keep their parts' room:
///    each later choice leaves each of them a part.
/// 5. The others choose one at a time, first the datum whose parts,
///    compared by name in name order, come first. Each takes the first by
///    name of the parts that still leave every datum not yet placed a
///    part. Where two such parts share that name, or two datums' parts
///    have the same names, it is on none.
///
/// A placement of every datum exists exactly when steps 1 and 2 leave
/// none out, and then only steps 4 and 5 leave datums out.
fn place(sets: &[&[usize]], rank: &[usize]) -> Vec<Result<usize, Out>> {
    let n = sets.len();
    let mut global: Vec<usize> = sets.iter().flat_map(|s| s.iter().copied()).collect();
    global.sort_unstable();
    global.dedup();
    let m = global.len();
    let local = |p: usize| global.binary_search(&p).unwrap_or(0);
    let named = |ps: &[usize]| -> Vec<usize> {
        let mut out: Vec<usize> = ps.iter().map(|&p| global[p]).collect();
        out.sort_unstable_by_key(|&p| (rank[p], p));
        out
    };
    let mut out: Vec<Option<Result<usize, Out>>> = vec![None; n];
    // Parts no further datum may take.
    let mut gone = vec![false; m];
    for (d, set) in sets.iter().enumerate() {
        if let [part] = set {
            out[d] = Some(Ok(*part));
            gone[local(*part)] = true;
        }
    }
    let mut edges: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut live = vec![false; n];
    for (d, set) in sets.iter().enumerate() {
        if out[d].is_some() {
            continue;
        }
        let mut on: Vec<usize> = set
            .iter()
            .map(|&p| local(p))
            .filter(|&p| !gone[p])
            .collect();
        on.sort_unstable();
        on.dedup();
        if on.is_empty() {
            out[d] = Some(Err(Out::Taken));
        } else {
            edges[d] = on;
            live[d] = true;
        }
    }
    let (mut mate_d, mut mate_p) = matching(&edges, &live, m);

    // 2: from each datum the matching leaves out, the alternating paths
    // reach every datum some maximum matching leaves out, and the parts
    // they could have.
    let mut group: Vec<usize> = (0..n).collect();
    let mut owner = vec![NONE; m];
    let mut seen = vec![false; n];
    let mut queue: std::collections::VecDeque<usize> =
        (0..n).filter(|&d| live[d] && mate_d[d] == NONE).collect();
    for &d in &queue {
        seen[d] = true;
    }
    while let Some(d) = queue.pop_front() {
        for &p in &edges[d] {
            if owner[p] != NONE {
                join(&mut group, d, owner[p]);
                continue;
            }
            owner[p] = d;
            let e = mate_p[p];
            if e != NONE && !seen[e] {
                seen[e] = true;
                join(&mut group, d, e);
                queue.push_back(e);
            }
        }
    }
    let mut short: FastMap<usize, (usize, Vec<usize>)> = FastMap::default();
    for d in (0..n).filter(|&d| seen[d]) {
        short.entry(root(&mut group, d)).or_default().0 += 1;
    }
    for p in (0..m).filter(|&p| owner[p] != NONE) {
        let r = root(&mut group, owner[p]);
        short.entry(r).or_default().1.push(p);
        gone[p] = true;
    }
    for d in (0..n).filter(|&d| seen[d]) {
        let (k, on) = &short[&root(&mut group, d)];
        out[d] = Some(Err(Out::TooFew(*k, named(on))));
        live[d] = false;
        mate_d[d] = NONE;
    }
    for p in (0..m).filter(|&p| gone[p]) {
        mate_p[p] = NONE;
    }
    for on in &mut edges {
        on.retain(|&p| !gone[p]);
    }

    // 3: every datum left is matched. An edge off the matching is in some
    // maximum matching where its part reaches a free part, or its ends lie
    // on one alternating cycle.
    let mut into: Vec<Vec<usize>> = vec![Vec::new(); m];
    for d in (0..n).filter(|&d| live[d]) {
        for &p in &edges[d] {
            into[p].push(d);
        }
    }
    let mut frees = vec![false; m];
    let mut queue: std::collections::VecDeque<usize> =
        (0..m).filter(|&p| !gone[p] && mate_p[p] == NONE).collect();
    for &p in &queue {
        frees[p] = true;
    }
    while let Some(q) = queue.pop_front() {
        for &d in &into[q] {
            let p = mate_d[d];
            if p != q && !frees[p] {
                frees[p] = true;
                queue.push_back(p);
            }
        }
    }
    let cycle = components(&edges, &live, &mate_d, &mate_p);
    let mut can: Vec<Vec<usize>> = vec![Vec::new(); n];
    let left: Vec<usize> = (0..n).filter(|&d| live[d]).collect();
    for d in left {
        can[d] = edges[d]
            .iter()
            .copied()
            .filter(|&p| p == mate_d[d] || frees[p] || cycle[d] == cycle[n + p])
            .collect();
        can[d].sort_unstable_by_key(|&p| (rank[global[p]], global[p]));
        if let [only] = can[d].as_slice() {
            out[d] = Some(Ok(global[*only]));
            gone[*only] = true;
            live[d] = false;
        }
    }

    // 4: datums left the same parts.
    let mut alike: FastMap<&[usize], Vec<usize>> = FastMap::default();
    for d in (0..n).filter(|&d| live[d]) {
        alike.entry(can[d].as_slice()).or_default().push(d);
    }
    for (on, datums) in &alike {
        if datums.len() > 1 {
            for &d in datums {
                out[d] = Some(Err(Out::Same(datums.len(), named(on))));
            }
        }
    }

    // 5: the others, in the order of their parts' names.
    let key = |d: usize| -> Vec<usize> { can[d].iter().map(|&p| rank[global[p]]).collect() };
    let mut order: Vec<(Vec<usize>, usize)> = (0..n)
        .filter(|&d| live[d] && out[d].is_none())
        .map(|d| (key(d), d))
        .collect();
    order.sort_unstable();
    for run in order.chunk_by(|a, b| a.0 == b.0) {
        if run.len() > 1 {
            for (_, d) in run {
                out[*d] = Some(Err(Out::Names));
            }
        }
    }
    let mut search = Search::new(m);
    for (_, d) in order {
        if out[d].is_some() {
            continue;
        }
        let open: Vec<usize> = can[d].iter().copied().filter(|&p| !gone[p]).collect();
        for one_name in open.chunk_by(|&a, &b| rank[global[a]] == rank[global[b]]) {
            let mut found = one_name.iter().filter_map(|&p| {
                search
                    .shift(d, p, &can, &gone, &mate_d, &mate_p)
                    .map(|path| (p, path))
            });
            let Some((p, path)) = found.next() else {
                continue;
            };
            if found.next().is_some() {
                out[d] = Some(Err(Out::Name(global[p])));
                break;
            }
            let old = mate_d[d];
            for (x, q) in path {
                mate_d[x] = q;
                mate_p[q] = x;
            }
            if old != NONE && mate_p[old] == d {
                mate_p[old] = NONE;
            }
            mate_d[d] = p;
            mate_p[p] = d;
            gone[p] = true;
            out[d] = Some(Ok(global[p]));
            break;
        }
    }
    out.into_iter()
        .map(|o| o.unwrap_or(Err(Out::Names)))
        .collect()
}

fn root(group: &mut [usize], mut at: usize) -> usize {
    while group[at] != at {
        group[at] = group[group[at]];
        at = group[at];
    }
    at
}

fn join(group: &mut [usize], a: usize, b: usize) {
    let (a, b) = (root(group, a), root(group, b));
    group[a.max(b)] = a.min(b);
}

/// A maximum matching of the `live` datums to the parts of their
/// `edges`, by shortest augmenting paths: each datum's part, each part's
/// datum, `NONE` for none.
fn matching(edges: &[Vec<usize>], live: &[bool], m: usize) -> (Vec<usize>, Vec<usize>) {
    let n = edges.len();
    let mut mate_d = vec![NONE; n];
    let mut mate_p = vec![NONE; m];
    for d in (0..n).filter(|&d| live[d]) {
        if let Some(&p) = edges[d].iter().find(|&&p| mate_p[p] == NONE) {
            mate_d[d] = p;
            mate_p[p] = d;
        }
    }
    let mut depth = vec![NONE; n];
    let mut next = vec![0; n];
    loop {
        depth.fill(NONE);
        let mut queue: std::collections::VecDeque<usize> =
            (0..n).filter(|&d| live[d] && mate_d[d] == NONE).collect();
        for &d in &queue {
            depth[d] = 0;
        }
        let mut free = false;
        while let Some(d) = queue.pop_front() {
            for &p in &edges[d] {
                match mate_p[p] {
                    NONE => free = true,
                    e if depth[e] == NONE => {
                        depth[e] = depth[d] + 1;
                        queue.push_back(e);
                    }
                    _ => {}
                }
            }
        }
        if !free {
            return (mate_d, mate_p);
        }
        next.fill(0);
        let starts: Vec<usize> = (0..n).filter(|&d| live[d] && mate_d[d] == NONE).collect();
        for start in starts {
            // Depth first along the layers, `through[i]` the part leading
            // from `stack[i]` to `stack[i + 1]`.
            let mut stack = vec![start];
            let mut through: Vec<usize> = Vec::new();
            while let Some(&d) = stack.last() {
                let Some(&p) = edges[d].get(next[d]) else {
                    depth[d] = NONE;
                    stack.pop();
                    through.pop();
                    continue;
                };
                next[d] += 1;
                match mate_p[p] {
                    NONE => {
                        mate_d[d] = p;
                        mate_p[p] = d;
                        for (&x, &q) in stack.iter().zip(&through) {
                            mate_d[x] = q;
                            mate_p[q] = x;
                        }
                        break;
                    }
                    e if depth[e] != NONE && depth[e] == depth[d] + 1 => {
                        through.push(p);
                        stack.push(e);
                    }
                    _ => {}
                }
            }
        }
    }
}

/// The strongly connected components of the alternating graph: datum `d`
/// is node `d` and leads to its parts off the matching, part `p` is node
/// `n + p` and leads to its datum.
fn components(
    edges: &[Vec<usize>],
    live: &[bool],
    mate_d: &[usize],
    mate_p: &[usize],
) -> Vec<usize> {
    let n = edges.len();
    let total = n + mate_p.len();
    // The successor after position `i` of node `v`'s edges, and the
    // position after it.
    let after = |v: usize, mut i: usize| -> (Option<usize>, usize) {
        if v < n {
            while live[v] && i < edges[v].len() {
                let p = edges[v][i];
                i += 1;
                if p != mate_d[v] {
                    return (Some(n + p), i);
                }
            }
            (None, i)
        } else if i == 0 && mate_p[v - n] != NONE {
            (Some(mate_p[v - n]), 1)
        } else {
            (None, 1)
        }
    };
    // Tarjan's algorithm, iterative.
    let mut index = vec![NONE; total];
    let mut low = vec![0; total];
    let mut on_stack = vec![false; total];
    let mut stack = Vec::new();
    let mut component = vec![NONE; total];
    let mut counter = 0;
    let mut count = 0;
    for start in 0..total {
        if index[start] != NONE {
            continue;
        }
        let mut calls: Vec<(usize, usize)> = vec![(start, 0)];
        index[start] = counter;
        low[start] = counter;
        counter += 1;
        stack.push(start);
        on_stack[start] = true;
        while let Some(&(v, i)) = calls.last() {
            let (w, i) = after(v, i);
            if let Some(last) = calls.last_mut() {
                last.1 = i;
            }
            if let Some(w) = w {
                if index[w] == NONE {
                    index[w] = counter;
                    low[w] = counter;
                    counter += 1;
                    stack.push(w);
                    on_stack[w] = true;
                    calls.push((w, 0));
                } else if on_stack[w] {
                    low[v] = low[v].min(index[w]);
                }
                continue;
            }
            calls.pop();
            if let Some(&(u, _)) = calls.last() {
                low[u] = low[u].min(low[v]);
            }
            if low[v] == index[v] {
                while let Some(w) = stack.pop() {
                    on_stack[w] = false;
                    component[w] = count;
                    if w == v {
                        break;
                    }
                }
                count += 1;
            }
        }
    }
    component
}

/// Alternating searches, each marking what it visits with its own stamp.
struct Search {
    stamp: Vec<u32>,
    from: Vec<usize>,
    now: u32,
}

impl Search {
    fn new(m: usize) -> Self {
        Self {
            stamp: vec![0; m],
            from: vec![NONE; m],
            now: 0,
        }
    }

    /// How the matching shifts so datum `d` takes part `p` and every other
    /// matched datum keeps a part: the datums moved, each with its new
    /// part. `None` where no shift does.
    fn shift(
        &mut self,
        d: usize,
        p: usize,
        can: &[Vec<usize>],
        gone: &[bool],
        mate_d: &[usize],
        mate_p: &[usize],
    ) -> Option<Vec<(usize, usize)>> {
        if mate_d[d] == p || mate_p[p] == NONE {
            return Some(Vec::new());
        }
        self.now += 1;
        self.stamp[p] = self.now;
        let mut queue = std::collections::VecDeque::from([p]);
        let mut end = NONE;
        'search: while let Some(u) = queue.pop_front() {
            let x = mate_p[u];
            for &q in &can[x] {
                if q == u || gone[q] || self.stamp[q] == self.now {
                    continue;
                }
                self.stamp[q] = self.now;
                self.from[q] = u;
                if mate_p[q] == NONE || q == mate_d[d] {
                    end = q;
                    break 'search;
                }
                queue.push_back(q);
            }
        }
        if end == NONE {
            return None;
        }
        let mut path = Vec::new();
        let mut at = end;
        while at != p {
            let u = self.from[at];
            path.push((mate_p[u], at));
            at = u;
        }
        Some(path)
    }
}

/// The locations of `pmi` whose two ends lie on two parts, no part
/// holding both: AP242 has no form of one (`DIMENSIONAL_LOCATION.wr2`).
/// An end on no part constrains nothing and lies on the other's.
pub(super) fn cross_part_locations(pmi: &Pmi, parts: &Parts) -> Vec<usize> {
    pmi.dimensions
        .iter()
        .enumerate()
        .filter(|(_, d)| d.location)
        .filter(|(_, d)| {
            let end = |at: usize| parts.of_items(d.features.get(at).map_or(&[], Vec::as_slice));
            let (a, b) = (end(0), end(1));
            !a.is_empty() && !b.is_empty() && !a.iter().any(|p| b.contains(p))
        })
        .map(|(at, _)| at)
        .collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;

    /// Every way to give each datum one of its parts, no two the same
    /// part, or `None` for a datum left out: the placements with the most
    /// datums placed.
    fn largest(sets: &[Vec<usize>]) -> Vec<Vec<Option<usize>>> {
        fn walk(
            sets: &[Vec<usize>],
            now: &mut Vec<Option<usize>>,
            found: &mut Vec<Vec<Option<usize>>>,
        ) {
            if now.len() == sets.len() {
                found.push(now.clone());
                return;
            }
            for &p in &sets[now.len()] {
                if !now.contains(&Some(p)) {
                    now.push(Some(p));
                    walk(sets, now, found);
                    now.pop();
                }
            }
            now.push(None);
            walk(sets, now, found);
            now.pop();
        }
        let mut found = Vec::new();
        walk(sets, &mut Vec::new(), &mut found);
        let most = found
            .iter()
            .map(|f| f.iter().flatten().count())
            .max()
            .unwrap_or(0);
        found.retain(|f| f.iter().flatten().count() == most);
        found
    }

    fn permutations(n: usize) -> Vec<Vec<usize>> {
        if n == 0 {
            return vec![Vec::new()];
        }
        let mut out = Vec::new();
        for shorter in permutations(n - 1) {
            for at in 0..n {
                let mut p = shorter.clone();
                p.insert(at, n - 1);
                out.push(p);
            }
        }
        out
    }

    fn run(sets: &[Vec<usize>], rank: &[usize]) -> Vec<Result<usize, Out>> {
        let slices: Vec<&[usize]> = sets.iter().map(Vec::as_slice).collect();
        place(&slices, rank)
    }

    /// Up to four datums of one letter on up to four parts, every set of
    /// parts for each, against a search of every placement: the result is
    /// the same whatever order the datums and the parts of one name come
    /// in, what is placed is part of a largest placement, and where every
    /// datum can be placed, a datum is left out only where it is one of
    /// several that can each be on only the same parts, or where names tie.
    #[test]
    fn datums_are_placed_by_their_sets_and_names_alone() {
        let subsets: Vec<Vec<usize>> = (1..16u32)
            .map(|bits| (0..4).filter(|p| bits >> p & 1 == 1).collect())
            .collect();
        let ranks = [
            [0, 1, 2, 3],
            [3, 1, 0, 2],
            [0, 0, 1, 2],
            [1, 0, 1, 0],
            [0, 0, 0, 1],
            [0, 0, 0, 0],
        ];
        let orders: Vec<Vec<Vec<usize>>> = (0..=4).map(permutations).collect();
        let mut cases = 0;
        let mut combo: Vec<usize> = Vec::new();
        // Each multiset of sets once, as a non-decreasing list of indices.
        let mut stack: Vec<Vec<usize>> = vec![Vec::new()];
        while let Some(at) = stack.pop() {
            combo.clone_from(&at);
            if at.len() < 4 {
                for next in at.last().copied().unwrap_or(0)..subsets.len() {
                    let mut longer = at.clone();
                    longer.push(next);
                    stack.push(longer);
                }
            }
            if combo.is_empty() {
                continue;
            }
            let sets: Vec<Vec<usize>> = combo.iter().map(|&i| subsets[i].clone()).collect();
            let alone: Vec<usize> = sets.iter().filter(|s| s.len() == 1).map(|s| s[0]).collect();
            if (1..alone.len()).any(|i| alone[..i].contains(&alone[i])) {
                // Datums on one part alone are one datum before placing.
                continue;
            }
            let n = sets.len();
            for rank in &ranks {
                cases += 1;
                let base = run(&sets, rank);
                for (d, got) in base.iter().enumerate() {
                    if let Ok(p) = got {
                        assert!(sets[d].contains(p), "{sets:?} {rank:?} {base:?}");
                        assert!(
                            base.iter().filter(|g| g.as_ref() == Ok(p)).count() == 1,
                            "{sets:?} {rank:?} {base:?}"
                        );
                    }
                }
                for order in &orders[n] {
                    let moved: Vec<Vec<usize>> = order.iter().map(|&i| sets[i].clone()).collect();
                    let got = run(&moved, rank);
                    for (j, &i) in order.iter().enumerate() {
                        assert_eq!(got[j], base[i], "{sets:?} {rank:?} {order:?}");
                    }
                }
                for relabel in &orders[4] {
                    if (0..4).any(|p| rank[relabel[p]] != rank[p]) {
                        continue;
                    }
                    let moved: Vec<Vec<usize>> = sets
                        .iter()
                        .map(|s| s.iter().map(|&p| relabel[p]).collect())
                        .collect();
                    let got = run(&moved, rank);
                    for d in 0..n {
                        assert_eq!(
                            got[d].as_ref().ok(),
                            base[d].as_ref().ok().map(|&p| &relabel[p]),
                            "{sets:?} {rank:?} {relabel:?}"
                        );
                    }
                }
                // The search runs on what a datum alone on a part leaves.
                let left: Vec<Vec<usize>> = sets
                    .iter()
                    .map(|s| {
                        if s.len() == 1 {
                            s.clone()
                        } else {
                            s.iter().copied().filter(|p| !alone.contains(p)).collect()
                        }
                    })
                    .collect();
                let found = largest(&left);
                assert!(
                    found.iter().any(|f| (0..n).all(|d| match &base[d] {
                        Ok(p) => f[d] == Some(*p),
                        Err(_) => true,
                    })),
                    "{sets:?} {rank:?} {base:?}"
                );
                let every = found.iter().all(|f| f.iter().all(Option::is_some));
                let short = (0..n).any(|d| matches!(base[d], Err(Out::Taken | Out::TooFew(..))));
                assert_eq!(every, !short, "{sets:?} {rank:?} {base:?}");
                for d in 0..n {
                    let missed = found.iter().any(|f| f[d].is_none());
                    assert_eq!(
                        missed,
                        matches!(base[d], Err(Out::Taken | Out::TooFew(..))),
                        "{sets:?} {rank:?} {base:?}"
                    );
                }
                if !every {
                    continue;
                }
                let on: Vec<Vec<usize>> = (0..n)
                    .map(|d| {
                        let mut on: Vec<usize> = found.iter().filter_map(|f| f[d]).collect();
                        on.sort_unstable();
                        on.dedup();
                        on
                    })
                    .collect();
                let distinct = (1..4).all(|p| !rank[..p].contains(&rank[p]));
                for d in 0..n {
                    let tied = on[d].len() > 1 && (0..n).any(|e| e != d && on[e] == on[d]);
                    assert_eq!(
                        tied,
                        matches!(base[d], Err(Out::Same(..))),
                        "{sets:?} {rank:?} {base:?}"
                    );
                    if distinct {
                        assert_eq!(tied, base[d].is_err(), "{sets:?} {rank:?} {base:?}");
                    }
                }
            }
        }
        assert!(cases > 3000, "{cases}");
    }
}
