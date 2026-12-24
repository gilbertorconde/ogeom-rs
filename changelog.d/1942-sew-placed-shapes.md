- **Fixed: sewing and healing placed shapes where they stand, and keeping a compound's solids (#1942, #1946, #1956).**
  - Sewing compares edges where they stand. Faces whose placements compose
    to one transform, through one datum, several datums holding the same
    transform, or a chain through datums holding the identity, are one
    place. Under a move, a turn, a mirror, a point mirror and any chain of
    them, which keep distances, they are sewn as stored and come back
    under the first face's placement. Two separate datums holding the same
    move used to leave a box sewn by `sew_measured` open in two shells.
  - Two copies of one shell put in one place, by two datums holding one
    transform, by one placement given twice, or by a datum holding the
    identity beside none, stay two instances: each keeps its own edges and
    nothing of one is joined to the other. Only a face given again the
    same way round is another copy; a face given once each way round is
    one wall between two cells and is sewn to both.
  - Where placements differ, or they scale, each face standing elsewhere
    than unplaced is baked first, so a gap asked for and every tolerance
    stated are distances where the faces stand. Faces all under one scale
    that the sewing changes nothing of come back as given, so a scaled
    instance keeps its definition's faces. A baked closed rim keeps its phase: its trim starts at
    the rim's vertex, the way its curve goes, where it used to start at
    the chart's first column, so a band whose rim starts half way round
    came back wound the wrong way, or its shell facing in, under a
    mirror. A face sewing rebuilds keeps its surface's placement.
  - `sew_measured` no longer refuses a face baked out of its placement or
    placed as a whole; it refuses only a closed shell whose faces it
    turned where the shell cannot be meshed to tell which way it faces.
  - `check` reports a closed edge whose pcurve starts away from its
    curve's start, which a nearest-point measure along the curve does not
    see: outside the edge's tolerance where it claims same parameter, and
    outside the wider of the edge's and its vertex's otherwise, unless the
    vertex holds the whole edge, where any start would lie inside it.
  - `fix_shape` on a compound keeps its solids as they are, the same nodes
    under the same placements, so their colours and names stay, and sews
    only its loose faces and shells, nested compounds included, beside
    them. It used to return a compound of one box solid placed twice as
    two shells. A loose face given once each way round, as a wall between
    two cells, is sewn both ways; it used to be dropped as a repeat,
    leaving both cells open. A repair that would leave fewer solids than it was given
    is refused by name. A shell with free bounds that sewing closes with
    no edge left free is taken as sewn even where no edge was joined, as
    when its faces stand under separate datums putting them in one place.
  - `FixReport::free_bounds` names each solid's free bounds on its own, so
    a solid left open beside a loose face that walks the same edges is
    reported with its opening, where nothing was reported.
  - New: `FixReport::placements_dropped` counts the placements moving
    nothing that `fix_shape` drops, an occurrence's, a face's surface's or
    an edge curve's.
  - A model moved out of a `Model::atomically` edit and kept no longer
    copies itself into the finished edit's slot on its first later write;
    it lets go of the slot instead.
