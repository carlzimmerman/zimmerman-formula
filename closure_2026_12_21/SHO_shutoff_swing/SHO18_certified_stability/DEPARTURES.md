# Departures

1. The lane text asks for "p' < 0 at a point implies some direction has a growing mode, for either sign of Z". That is false for
   Z < 0 when p < 0. Proved instead: for p > 0 with either sign of Z, for Z > 0 with no condition on p, and the exception itself.
2. The altered twin keeps the original theorems and adds each altered copy beside its original. That way each failure is its own and
   does not come from another altered theorem.
3. `SHO18.lean` imports one module of an earlier certified lane (`ELV1.Domain3`) besides Mathlib.
