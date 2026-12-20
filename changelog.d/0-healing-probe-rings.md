- **Changed: `fix_shape` reuses trimming rings when probing solid orientation.**
  Unchanged faces can share their drawn boundaries across the initial check,
  orientation repair and final check. Each pass still tests the same points
  and rays at its own deflection.
