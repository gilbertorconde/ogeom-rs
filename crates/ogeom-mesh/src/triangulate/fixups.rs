//! Repairs to a drawn mesh: orientation, collapsed sides, apex corners, ears, flat triangles.

use super::*;

/// Make the appended face meshes traverse their shared boundaries in
/// opposite directions, flipping as few faces as possible.
///
/// A closed oriented surface walks each interior edge once each way. A file
/// whose face orientation flags disagree with each other still *pairs* every
/// edge (closed by counting, two-sided nowhere), and every integral over the
/// result is reference-dependent garbage. The face flags cannot be judged
/// from the model's wires (a synthesised seam's occurrence directions are
/// chart bookkeeping, not 3D traversal), but the meshes tell the truth:
/// shared boundary vertices are anchored to their edges' own curves, so two
/// faces meeting along an edge carry bitwise-identical positions, and the
/// direction each walks them is right there in the triangles. Faces are
/// flood-filled across those shared runs, each constrained to oppose its
/// neighbour, and each connected component keeps the polarity that flips the
/// minority; flipping means reversing the piece's windings and negating its
/// normals. Conflicts are left standing: this repairs orientation, not
/// topology.
pub(super) fn orient_pieces(mesh: &mut Triangulation, pieces: &[(usize, usize)]) {
    use ogeom_core::FastMap;
    type Key = (u64, u64, u64);
    let key = |p: &Point| -> Key { (p.x.to_bits(), p.y.to_bits(), p.z.to_bits()) };

    // Directed boundary edges per piece, keyed by position: only each
    // piece's *border* edges (used once within the piece) face other pieces.
    let mut owners: FastMap<(Key, Key), Vec<(usize, bool)>> = FastMap::default();
    for (i, &(t0, t1)) in pieces.iter().enumerate() {
        let mut inside: FastMap<(u32, u32), u32> = FastMap::default();
        for t in &mesh.triangles[t0..t1] {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *inside.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        for t in &mesh.triangles[t0..t1] {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if inside.get(&(a.min(b), a.max(b))).copied() != Some(1) {
                    continue;
                }
                let (ka, kb) = (
                    key(&mesh.positions[a as usize]),
                    key(&mesh.positions[b as usize]),
                );
                // A side whose corners lie on one point (a triangle closing
                // at an apex, or a fan ruled onto a seam that shrinks to a
                // point) is walked no way at all, and says nothing of
                // which way its pieces turn.
                if ka == kb {
                    continue;
                }
                // One undirected key, direction recorded: `true` where this
                // piece walks the smaller key first.
                let (lo, hi, forward) = if ka <= kb {
                    (ka, kb, true)
                } else {
                    (kb, ka, false)
                };
                owners.entry((lo, hi)).or_default().push((i, forward));
            }
        }
    }

    // Manifold constraints: exactly two pieces sharing a run. Same recorded
    // direction means exactly one must flip. A pair of faces shares many
    // runs and slop can corrupt a few, so each pair's constraint is the
    // majority of its runs, and ties abstain rather than guess. Everything
    // is aggregated in sorted order, so the answer does not depend on hash
    // iteration.
    let mut votes: std::collections::BTreeMap<(usize, usize), (u32, u32)> =
        std::collections::BTreeMap::new();
    for list in owners.values() {
        if let [(a, fa), (b, fb)] = list[..]
            && a != b
        {
            let pair = (a.min(b), a.max(b));
            let entry = votes.entry(pair).or_insert((0, 0));
            if fa == fb {
                entry.0 += 1;
            } else {
                entry.1 += 1;
            }
        }
    }
    // Strongest constraints first: a pair vouched for by many runs outranks
    // one hanging on a sliver, so when the graph carries a contradiction
    // (an odd cycle born of slop), the weakest link is the one disbelieved.
    // Union-find with parity keeps the whole resolution order-independent.
    // A pair whose runs split evenly still says the faces touch: it joins
    // the components with the consistent-shell prior, at zero strength, so
    // a fragment cannot drift off and choose its polarity alone.
    let mut constraints: Vec<(u32, usize, usize, bool)> = votes
        .iter()
        .map(|(&(a, b), &(same, opposite))| (same.abs_diff(opposite), a, b, same > opposite))
        .collect();
    constraints.sort_by(|x, y| y.0.cmp(&x.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));

    let mut parent: Vec<usize> = (0..pieces.len()).collect();
    // Whether a piece is flipped relative to its parent.
    let mut parity: Vec<bool> = vec![false; pieces.len()];
    fn find(parent: &mut [usize], parity: &mut [bool], i: usize) -> (usize, bool) {
        if parent[i] == i {
            return (i, false);
        }
        let (root, above) = find(parent, parity, parent[i]);
        parent[i] = root;
        parity[i] ^= above;
        (root, parity[i])
    }
    for &(_, a, b, same_direction) in &constraints {
        let (ra, pa) = find(&mut parent, &mut parity, a);
        let (rb, pb) = find(&mut parent, &mut parity, b);
        // One of a same-direction pair flips: their parities must differ.
        let need = same_direction;
        if ra == rb {
            // Agreeing or contradicting, the die is cast; a contradiction
            // here lost to stronger evidence.
            continue;
        }
        parent[rb] = ra;
        parity[rb] = (pa != pb) != need;
    }

    let mut flip: Vec<bool> = vec![false; pieces.len()];
    let mut components: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (i, f) in flip.iter_mut().enumerate() {
        let (root, p) = find(&mut parent, &mut parity, i);
        *f = p;
        components.entry(root).or_default().push(i);
    }
    for members in components.values() {
        let flipped = members.iter().filter(|&&i| flip[i]).count();
        if flipped * 2 > members.len() {
            for &i in members {
                flip[i] = !flip[i];
            }
        }
    }

    for (i, &(t0, t1)) in pieces.iter().enumerate() {
        if !flip[i] {
            continue;
        }
        let mut flipped_vertices: Vec<u32> = Vec::new();
        for t in &mut mesh.triangles[t0..t1] {
            t.swap(1, 2);
            flipped_vertices.extend_from_slice(&t[..]);
        }
        flipped_vertices.sort_unstable();
        flipped_vertices.dedup();
        for v in flipped_vertices {
            mesh.normals[v as usize] = -mesh.normals[v as usize];
        }
    }
}

/// Join the two corners of every side that runs between two copies of one
/// degenerate point, and drop each triangle left with two corners the same.
///
/// A chart ring closes against a row where the surface collapses to a
/// point (a cone's apex, a sphere's pole, a patch's collapsed side) by
/// running along it: one side of the chart, one point in space. The
/// triangle on that side has no area, its two corners two vertices at the
/// apex. Joined into one, the fan round the apex shares that vertex and
/// the triangle goes; its other two sides become one, so the face's
/// outline in space is what it was. Copies within the confusion distance
/// count as one point, since a pole lifted at two `u` differs in its last
/// bits. The joined vertex keeps the position smallest by its bits, so two
/// faces joining the same pair keep the same one. Every corner keeps the
/// parameters and normal it had in its own triangle.
pub(super) fn join_collapsed_sides(
    mesh: &mut Triangulation,
    degenerate: &mut Vec<bool>,
    tol: Tolerances,
) {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let n = mesh.positions.len();
    let mut parent: Vec<usize> = (0..n).collect();
    let bits = |p: Point| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
    let mut joined = false;
    for t in &mesh.triangles {
        for k in 0..3 {
            let (a, b) = (t[k] as usize, t[(k + 1) % 3] as usize);
            if a == b
                || !degenerate[a]
                || !degenerate[b]
                || mesh.positions[a].distance(mesh.positions[b]) > tol.confusion()
            {
                continue;
            }
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            if ra == rb {
                continue;
            }
            let keep_a = (bits(mesh.positions[ra]), ra) < (bits(mesh.positions[rb]), rb);
            let (kept, gone) = if keep_a { (ra, rb) } else { (rb, ra) };
            parent[gone] = kept;
            joined = true;
        }
    }
    if !joined {
        return;
    }
    let at_vertex = mesh.vertex_parameters();
    let mut index = vec![u32::MAX; n];
    let mut kept = Triangulation::new();
    kept.deflection_met = mesh.deflection_met;
    let mut kept_parameters = Vec::new();
    let mut kept_degenerate = Vec::new();
    for i in 0..n {
        if root(&mut parent, i) == i {
            index[i] = u32::try_from(kept.positions.len()).unwrap_or(u32::MAX);
            kept.positions.push(mesh.positions[i]);
            kept.normals.push(mesh.normals[i]);
            kept_parameters.push(at_vertex[i].unwrap_or((0.0, 0.0)));
            kept_degenerate.push(degenerate[i]);
        }
    }
    for i in 0..n {
        index[i] = index[root(&mut parent, i)];
    }
    for (t, (uv, normals)) in mesh
        .triangles
        .iter()
        .zip(mesh.corner_parameters.iter().zip(&mesh.corner_normals))
    {
        let [a, b, c] = t.map(|v| index[v as usize]);
        if a != b && b != c && c != a {
            kept.triangles.push([a, b, c]);
            kept.corner_parameters.push(*uv);
            kept.corner_normals.push(*normals);
        }
    }
    // The deprecated per-vertex parameters, kept filled: a joined vertex
    // holds its own copy's, and the corners keep theirs.
    let corners = std::mem::take(&mut kept.corner_parameters);
    kept.set_vertex_parameters(kept_parameters);
    kept.corner_parameters = corners;
    *mesh = kept;
    *degenerate = kept_degenerate;
}

/// Give each corner at a degenerate vertex the parameters and normal it
/// has in its own triangle.
///
/// At a cone's apex or a sphere's pole every `u` names the same point, so
/// the corner's `u` is free. It takes the middle of the triangle's other
/// two corners' `u` and keeps its own `v`: the triangle is then well shaped
/// in the chart, the mean of its corners lies on its own patch, and the
/// corner's normal is the limit along the ruling or meridian the triangle
/// meets the apex by. A side collapsed along `v` (a patch's) is the same
/// with the two directions swapped.
pub(super) fn apex_corners(
    mesh: &mut Triangulation,
    degenerate: &[bool],
    surface: &SurfaceGeometry,
    placement: &ogeom_math::Transform,
    reversed: bool,
    tol: Tolerances,
) {
    if !degenerate.iter().any(|&d| d) {
        return;
    }
    for (t, (uv, normals)) in mesh.triangles.iter().zip(
        mesh.corner_parameters
            .iter_mut()
            .zip(mesh.corner_normals.iter_mut()),
    ) {
        let original = *uv;
        for k in 0..3 {
            if !degenerate[t[k] as usize] {
                continue;
            }
            let others: Vec<(f64, f64)> = [(k + 1) % 3, (k + 2) % 3]
                .into_iter()
                .filter(|&j| !degenerate[t[j] as usize])
                .map(|j| original[j])
                .collect();
            if others.is_empty() {
                continue;
            }
            let Some(at) = toward_others(surface, original[k], &others, tol) else {
                continue;
            };
            uv[k] = at;
            if let Some(n) = limit_normal(surface, at.0, at.1, tol) {
                let n = placement.apply_vector(n);
                normals[k] = if reversed { -n } else { n };
            }
        }
    }
}

/// The parameters a corner at a degenerate point takes in a triangle whose
/// other corners are `others`: the free parameter (`u` at a pole or apex,
/// `v` on a side collapsed along it) is their mean, the other is the
/// corner's own. Every value of the free parameter names the same point,
/// so this is the column the triangle reaches the point by. `None` where
/// the surface has no derivatives there.
pub(super) fn toward_others(
    surface: &SurfaceGeometry,
    (u, v): (f64, f64),
    others: &[(f64, f64)],
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let (du, dv) = surface.d1_at(u, v, tol).ok()?;
    #[allow(clippy::cast_precision_loss, reason = "one or two corners")]
    let count = others.len() as f64;
    Some(if du.magnitude() <= dv.magnitude() {
        (others.iter().map(|o| o.0).sum::<f64>() / count, v)
    } else {
        (u, others.iter().map(|o| o.1).sum::<f64>() / count)
    })
}

/// Turn the chord of every triangle of a curved face drawn across three
/// points of one edge.
///
/// Where the face's border bulges out of the chart's straight chords, the
/// triangulation can close off a point inside an edge with its two
/// neighbours along it: an ear, its two border sides the edge's and its
/// third a chord under them. Its corners are the edge's alone, so it does
/// not lie on the face's surface but on the edge's own bend, and the face
/// across the edge, its border bulging the same way in its chart, can draw
/// the very same triangle wound the other way. Welded, the two are a fin
/// with no inside, and the chord is four triangles' side. The ear's chord
/// is turned to the far corner of the triangle across it, where that keeps
/// both triangles wound as they were in the chart: the point inside the
/// edge then reaches into the face. An ear whose middle is a vertex of the
/// face is a corner of two edges and is left. `parameters` are the chart
/// points by vertex and `corners` the face's vertices with their
/// tolerances.
pub(super) fn open_edge_ears(
    mesh: &mut Triangulation,
    parameters: &[(f64, f64)],
    corners: &[(Point, f64)],
    max_edge: Option<f64>,
    tol: Tolerances,
) {
    let mut across: ogeom_core::FastMap<(u32, u32), usize> = ogeom_core::FastMap::default();
    let mut uses: ogeom_core::FastMap<(u32, u32), usize> = ogeom_core::FastMap::default();
    for (i, t) in mesh.triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            across.insert((a, b), i);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let border = |a: u32, b: u32| uses.get(&(a.min(b), a.max(b))) == Some(&1);
    let chart = |t: [u32; 3]| {
        let [a, b, c] = t.map(|i| parameters[i as usize]);
        (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
    };
    let mut changed = vec![false; mesh.triangles.len()];
    for i in 0..mesh.triangles.len() {
        if changed[i] {
            continue;
        }
        let t = mesh.triangles[i];
        for k in 0..3 {
            let (a, m, b) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            if !border(a, m) || !border(m, b) || border(b, a) {
                continue;
            }
            let at = mesh.positions[m as usize];
            if corners
                .iter()
                .any(|&(p, within)| p.distance(at) <= within.max(tol.confusion()))
            {
                continue;
            }
            let Some(&j) = across.get(&(a, b)) else {
                continue;
            };
            if changed[j] || j == i {
                continue;
            }
            let other = mesh.triangles[j];
            let Some(c) = other.iter().copied().find(|&v| v != a && v != b) else {
                continue;
            };
            if max_edge.is_some_and(|max| {
                !crate::discretize::within_length(at, mesh.positions[c as usize], max)
            }) {
                continue;
            }
            let side = chart(t).signum();
            let (first, second) = ([a, m, c], [m, b, c]);
            if chart(first).signum() != side || chart(second).signum() != side {
                continue;
            }
            mesh.triangles[i] = first;
            mesh.triangles[j] = second;
            changed[i] = true;
            changed[j] = true;
            break;
        }
    }
}

/// How many times [`split_flat_triangles`] goes round a face: one per flat
/// triangle in the longest row of them along one line.
const FLAT_PASSES: usize = 16;

/// Take apart every triangle whose corners lie on one line in space.
///
/// A chart triangle can be sound and its lift have no area: on a cone, the
/// apex and two points on one ruling, the apex taken at another `u`. Its
/// edges pair with its neighbours', so a weld finds the mesh closed, but a
/// reader that drops triangles with no area (as a 3MF reader may) finds a
/// hole where it was. The corner on the long side splits the neighbour
/// across that side in two instead, and the flat triangle goes: the pair's
/// outline, and so every edge the face shares, is what it was.
pub(super) fn split_flat_triangles(
    mesh: &mut Triangulation,
    max_edge: Option<f64>,
    tol: Tolerances,
) {
    let mut across: ogeom_core::FastMap<(u32, u32), usize> = ogeom_core::FastMap::default();
    for (i, t) in mesh.triangles.iter().enumerate() {
        for k in 0..3 {
            across.insert((t[k], t[(k + 1) % 3]), i);
        }
    }
    let at = |mesh: &Triangulation, i: u32| mesh.positions[i as usize];
    // Whether `m` lies on the segment from `p` to `q`, strictly between them.
    let between = |p: Point, q: Point, m: Point| {
        let side = q - p;
        let length = side.magnitude();
        if length <= tol.confusion() {
            return false;
        }
        let along = (m - p).dot(side) / (length * length);
        let off = (m - p).cross(side).magnitude() / length;
        off <= tol.confusion()
            && along * length > tol.confusion()
            && (1.0 - along) * length > tol.confusion()
    };
    let flat = |mesh: &Triangulation, t: [u32; 3]| {
        let [a, b, c] = t.map(|i| at(mesh, i));
        (b - a).cross(c - a).magnitude()
            <= tol.confusion() * a.distance(b).max(b.distance(c)).max(c.distance(a))
    };
    let mut gone = vec![false; mesh.triangles.len()];
    // A ruling can carry several flat triangles in a row, each the other's
    // neighbour across its long side: the one whose neighbour has area goes
    // first, and the next pass finds the one inside it a neighbour that
    // now has area too.
    for _ in 0..FLAT_PASSES {
        let mut split = false;
        for i in 0..mesh.triangles.len() {
            if gone[i] {
                continue;
            }
            let t = mesh.triangles[i];
            // The corner `m` on the side from `p` to `q`, wound `p, q, m`.
            let Some([p, q, m]) = (0..3)
                .map(|k| [t[k], t[(k + 1) % 3], t[(k + 2) % 3]])
                .find(|[p, q, m]| between(at(mesh, *p), at(mesh, *q), at(mesh, *m)))
            else {
                continue;
            };
            let Some(&n) = across.get(&(q, p)) else {
                continue;
            };
            if n == i || gone[n] {
                continue;
            }
            let other = mesh.triangles[n];
            let Some(&d) = other.iter().find(|&&v| v != p && v != q) else {
                continue;
            };
            if max_edge
                .is_some_and(|max| !crate::discretize::within_length(at(mesh, m), at(mesh, d), max))
            {
                continue;
            }
            let halves = [[q, m, d], [m, p, d]];
            if halves.iter().any(|h| flat(mesh, *h)) {
                continue;
            }
            gone[i] = true;
            mesh.triangles[n] = halves[0];
            for k in 0..3 {
                across.insert((halves[0][k], halves[0][(k + 1) % 3]), n);
            }
            across.remove(&(q, p));
            across.remove(&(p, q));
            let added = mesh.triangles.len();
            mesh.triangles.push(halves[1]);
            gone.push(false);
            for k in 0..3 {
                across.insert((halves[1][k], halves[1][(k + 1) % 3]), added);
            }
            split = true;
        }
        if !split {
            break;
        }
    }
    let mut kept = gone.iter();
    mesh.triangles
        .retain(|_| !kept.next().copied().unwrap_or(false));
}
