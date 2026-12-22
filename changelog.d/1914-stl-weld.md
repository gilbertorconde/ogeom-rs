- **Changed: faster vertex welding and STL import (#1914).** Exact copies of
  retained vertices skip the neighbouring cell search. Binary STL reserves
  space from the checked facet count, and both encodings fill the zero
  parameters only for the welded mesh.
