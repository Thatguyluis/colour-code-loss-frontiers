# Lean audit: defects found in the certificate project (18 Dec 2026)

None of these changes the truth of a certified statement. They are cosmetic or
documentation defects in the Lean sources. The sources are frozen for this release
(a change means a rebuild of up to 50 minutes), so they are recorded here and should
be corrected at the next build.

1. **`pairTable` docstring is wrong.** `Loss/Engine.lean` says "XOR of two columns from
   different groups -> one representative pair". The code pushes EVERY pair with that
   XOR value, not one. Keeping all pairs is what makes the weight-3 and weight-4
   branches of `minWeight` complete, so the docstring describes a weaker (and unsound)
   version of the code. Correct the comment, not the code.

2. **`witnessOK` is dead code.** No certificate calls it. A reader can take the name
   `witness_k` to mean that an explicit fault vector is verified; it is not. Either
   delete `witnessOK` or state in the file that it is unused. The paper now says it is
   unused.

3. **`Spec.dual` is dead code, and would be wrong if used.** It flips only the check
   kind of each schedule entry and leaves the face lists and the logical support alone,
   so on a code whose X and Z faces differ (the rotated surface code) it would produce a
   spec that `validSchedule` rejects. The X-memory certificates do not call it: the
   exporter writes a dualized `Spec` literal. Delete `Spec.dual`, or make it swap the
   face lists and the logical support as well.

4. **`subsets` is a `partial def`** although it is structurally recursive on its list
   argument. Under `native_decide` this does not weaken the certificate, but it means
   the kernel neither reduces it nor checks its termination. Make it a total definition.

5. **An unused binder warning** in `Loss/Engine.lean` line 140 (`c` in `rowvec`), which
   the build prints. Rename it `_c`.

6. **A magic constant.** The builder gives each ungrouped fault location the group id
   `1000000 + locs.size`, which keeps it apart from the per-CX group ids only because the
   circuits here have far fewer than a million locations and gates. Use one shared
   counter instead.

7. **The axiom printout is incomplete.** `Loss.lean` prints the axioms of twelve theorems,
   drawn from nine of the twelve files: CC3X, SC3 and SC3X are absent, and no `upper_k`
   appears. Add one theorem from each missing file and one `upper_k`, so that the printout
   covers every file and every theorem kind. Until then the paper says exactly which twelve
   are printed.
