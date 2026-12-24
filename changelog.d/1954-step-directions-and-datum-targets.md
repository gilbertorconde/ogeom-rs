- **Fixed: directions of any length, and datum targets that do not read (#1954).**
  `Direction::from_ratios` and `Direction2::from_ratios` take a direction
  from ratios of any finite length, scaling by a power of two where their
  squares overflow or underflow, and agree to the bit with `Direction::new`
  wherever that accepts them under tolerances whose confusion distance is
  at least `1e-150`. `Vector::normalized` and `Vector2::normalized` no
  longer return a zero vector where the squares overflow, and name the
  true magnitude when they refuse; what they accept costs no more than
  before. `Vector::unit_exponent` and `Vector2::unit_exponent` give a
  vector scaled to its largest component with the power of two taken out.
  The STEP reader reads every direction through `from_ratios`. A datum
  target any part of which does not read is left out with a warning naming
  the target and what did not read, where it was dropped silently or read
  without its size; a size written as a plain measure item reads, and a
  size that is no length is refused. A target whose identifier ends in no
  number reads as target 1 with a warning, and one whose identifier starts
  with no letter takes that of the datum the file relates it to.
