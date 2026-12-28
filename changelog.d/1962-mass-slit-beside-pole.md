- **Fixed: a solid holding a slit beside a face no walk reads is measured on its faces (#1962).**
  `volume_properties` counted a face walking an edge out and back (a slit
  the booleans leave, or a seam written as an ordinary edge used twice)
  with the other faces holding that edge, so where one of those could not
  be walked (a sphere holding its pole) the walks read as disagreeing and
  the measure fell back to the mesh at the default chord: a pocket's floor
  loop of radius 4 over corners rounded at 3.995 read its fill as 211.84
  for a closed form of 190.77. Where an edge's walks do not balance, the
  walks of a face walking it out and back are now set aside, and the
  solid is measured on its faces; where they balance they are kept, tying that
  face to its neighbours as before.
