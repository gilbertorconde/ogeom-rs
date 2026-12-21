- **Changed: Faster B-spline curve and surface fitting.** Grid fits share
  the equation factorization and basis evaluations across rows or columns
  with the same parameters. Sampled fits reuse the measured error of the
  selected fit and keep the same between-sample checks.
