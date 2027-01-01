- **Fixed: a blend beside a face on a trimmed surface is built as on the surface under it**
  - A plain cylinder read from a file that states its wall as a trimmed
    cylinder was refused a round at its rims; the trim now comes off before
    the faces are read, for every `BlendRequest`. The blend functions that
    take no request still read the trim.
  - After a blend built this way, every face in the model on those surfaces,
    the input solid's included, stands on the whole surface, the same points
    under the same parameters; a refused request leaves every trim.
