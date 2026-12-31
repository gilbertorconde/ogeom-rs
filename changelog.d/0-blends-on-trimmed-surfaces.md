- **Fixed: a blend beside a face on a trimmed surface is built as on the surface under it**
  - A plain cylinder read from a file that states its wall as a trimmed
    cylinder was refused a round at its rims; the trim now comes off before
    the faces are read, for every `BlendRequest`.
  - A solid blended this way stands on the whole surfaces after, the same
    points under the same parameters; a refused one keeps its trims.
