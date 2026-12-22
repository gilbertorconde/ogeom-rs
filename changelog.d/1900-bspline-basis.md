- **Changed: Faster B-spline evaluation (#1900).** Linear, quadratic and
  cubic splines use fixed-size control windows and derivative tables.
  Surface derivatives reuse one row of scratch across partial orders.
  The arithmetic order of each result is unchanged.
