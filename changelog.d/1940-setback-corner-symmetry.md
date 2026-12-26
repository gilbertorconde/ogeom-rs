- **Fixed: a setback corner is the same whatever order the solid stores its faces in, and wherever the solid stands (#1940).**
  `round_vertex_setback`, and a request's `setback` corners of one radius,
  closed the opening between the bands with a patch fitted over a plane
  whose axes came from the opening's widest spread. Where the opening
  spreads alike every way, as at a cube's corner with equal setbacks, that
  axis was left to rounding, and the corner changed with the order of the
  solid's faces: on a 20 cube at radius 2 set back 5 the solid's volume
  ran from 7946.48 to 7947.46 by order, and none of those corners had the
  corner's own symmetry.
  - The opening is now closed by the transfinite blend of its sides'
    ribbons over the polygon inscribed in a circle with sides in
    proportion to theirs, a face on each side, tangent to every band end
    and face trim within the bands' fit target. The polygon turns and
    mirrors with the opening, so the patch is the same, each control
    within a tenth of the confusion tolerance, whatever order the faces
    are stored in, whichever order a request names its edges in, and on
    the solid turned or mirrored; a cube's corner with equal radii and
    setbacks has the corner's three-fold symmetry and its three mirrors.
    The cube above now has 7944.834 for every order.
  - Each ribbon bends at its corners as the curve it runs onto does, so
    the patch meets each corner to second order, and a side's slopes are
    held back where they would carry it past the opening's middle.
  - At a convex corner each face's normal is proved within the narrowest
    cone holding the faces' normals, to the fit target, from the Bernstein
    coefficients of its normal on each knot rectangle, so the patch
    nowhere turns past a face; a shallow dimple whose normals stay inside
    the cone is not excluded (#2005). A corner set back just past its
    radius no longer turns past its faces. Where it is not proved, the
    corner is refused by name (`NotDone`).
  - The patch is built relative to the vertex, its sides first carried
    onto one corner shared by each two: far from the origin the edges
    meet only to the rounding of their coordinates, and the blend turned
    that gap into the twists it reads at the corners. It is then moved to
    where the solid stands and its fit read again on the surfaces as
    stored. A corner a million away is the one near the origin moved, but
    for what rounding there changes in the bands. Where the rounding of
    its own coordinates turns it past the fit target, as at a corner set
    back a thousandth past its radius some ten million radii out, it is
    refused by name (`NotDone`).
  - A patch of five sides or more that misses the bands' fit target on
    its net is fitted again on nets twice and four times as fine, as one
    of three or four sides is.
  - Each face is proved within the bands' fit target of the vertex's
    planes, as every corner patch is, its net held inside them where it is
    not, and then proved free of folds; refused by name (`NotDone`) where
    it is not. Nothing is proved of the patch against the solid's other
    faces. The fold and cone proofs take a coefficient only past the
    rounding its computation may carry.
  - The blend weighs its sides with their distances to the sixth power,
    where other vertex patches of five sides or more take the fourth.
  - The corner's patch is one face per side of the opening (six at a
    box's corner), meeting each other tangent, where it was one face.
