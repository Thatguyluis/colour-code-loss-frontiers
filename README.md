# Loss-and-fault frontiers for the triangular colour code

Archived version 1.0.0: DOI [10.5281/zenodo.25397880](https://doi.org/10.5281/zenodo.25397880). All versions: [10.5281/zenodo.25397879](https://doi.org/10.5281/zenodo.25397879).

This archive holds the code, the data and the Lean 4 certificates for the paper
**"Exact Pauli-envelope loss-and-fault frontiers for interleaved triangular
colour-code circuits, with Lean 4 certificates at d = 3, 5"** (December 2026). The paper is in
`paper/`. You do not need the paper to use this archive, but the paper states the
model, the scope limits and what is trusted.

## What the work is about

An atom that is lost in a neutral-atom processor goes away in the middle of the
circuit: the gates that follow it do not occur, its readout is masked, and the
decoder learns *which* atom was lost but not *when*. This archive computes, for
syndrome extraction of the triangular 6.6.6 colour code with two ancillas per
face and two extraction rounds, the exact frontier

    D_env(n_l) = the smallest number of circuit fault groups n_p that can give an
                 undetectable logical error, when n_l atom-lifetimes are lost,

in the linearized Pauli-envelope model. The condition `2 n_p < D_env(n_l)` is
sufficient (one side only) for correctability under skip-gate loss.

## What the archive shows

- Full frontiers at d = 3 and d = 5, and small n_l at d = 7.
- At d = 3, an **exhaustive** enumeration of all 468,433,740 valid depth-6
  two-ancilla schedules. 178,560 of them reach the full circuit distance 3 in
  both memory bases, and 38,400 of those also reach D_env(1) = 2, which is the
  most that the bound D_env(n_l) <= d - n_l permits. Schedule C3-C is one of
  them: its frontier is 3, 2, 1, 0 in both memories.
- At d = 5, schedule B has the frontier 4, 3, 2, 1, 0 in both memories.
- Finite-instance Lean 4 certificates for the d = 3 and d = 5 rows that the
  paper marks as certified.

## What is certified, what is computed, and what is searched

Keep these differences in mind. Nothing in this archive is a proof of the model:
the paper's Section 2 defines the model in mathematics, and no theorem connects
that definition to the code.

- **Certified in Lean 4**: the table entries that Section 5 of the paper lists,
  for the schedules named there. These are finite-instance boolean evaluations
  (`native_decide`), not a formalization of the model of Section 2: Lean checks
  that the engine's checker returns the stated values for each instance, and
  there is no proved bridge from the engine to Section 2's definitions. Lean
  builds the circuit from the schedule itself. The paper gives the trusted
  computing base in full: the Lean toolchain, the engine, the builder, and, per
  certificate, the schedule literal, the face lists, the logical support, the
  circuit dimensions and the theorem statements. The face lists are **not**
  checked in Lean to define the code; they were checked in Python. At an entry
  of 0 where the logical is erased, the Lean upper-bound theorem holds
  trivially, and the entry rests on the `erased_k` theorem together with engine
  code; Section 5 of the paper says which entries these are.
- **Computed, not certified**: every other frontier, by the Python solvers. Two
  separate implementations (a symbolic solver and a Pauli-frame replica, written
  in this project with the same AI assistance, so not independent authors) agree
  on every certified entry. The d = 3 enumeration counts are computed by
  the C enumerator (`code/d3c/d3enum.c`), cross-checked as the paper and
  `code/d3c/README.md` describe; they are not mechanized.
- **Searched**: the schedule searches at d = 5 and d = 7. They find schedules;
  they do not show that a better schedule does not exist. At d = 3 the
  enumeration covers every depth-6 two-ancilla schedule, so within that class
  the answer is complete, by computation.
- The d = 7 rows are computed only, and the d = 7 schedule is not known to be
  the best one.

## Layout

| Folder | What is in it |
|---|---|
| `paper/` | The paper: Markdown source and PDF. |
| `arxiv/` | The LaTeX source for arXiv (`main.tex`, made from the Markdown by pandoc), the PDF it builds, and `arxiv_source.zip`. |
| `code/` | Every script that the paper names, the schedule files (the canonical inputs) and the `frontier_*.json` results. |
| `code/d3c/` | The C enumerator for the exhaustive d = 3 enumeration, its validation scripts, its own method note (`code/d3c/README.md`) and the compressed output. |
| top level | This README, `LICENSE`, `CITATION.cff`, `.zenodo.json` (the archive's metadata), `REFERENCES_CHECKED.md` (the record of how each reference of the paper was checked) and `SHA256SUMS`. |
| `lean/` | The Lean 4 project: `Loss/Engine.lean` (the model and the checker), `Loss/Build.lean` (the circuit builder), twelve certificate files, `Loss.lean` with the `#print axioms` lines, and `AXIOMS.txt` from a clean build. `lean/lean_audit_findings.md` lists known cosmetic defects in the Lean sources. |

## Environment

Python 3.13.18, numpy 2.5.3, ortools 9.15 (CP-SAT), stim 1.16.0 (for the layout
indices, the regression test of the symbolic simulator and the external checks of
Section 3.2). Lean 4.37.1, pinned by `lean/lean-toolchain`; core Lean only, no
Mathlib and no other package (`lean/lake-manifest.json` lists no dependency).
The C enumerator needs a C compiler with OpenMP (the runs reported used gcc 13.3).

To install:

    pip install numpy ortools stim

and the Lean toolchain through `elan` (https://github.com/leanprover/elan);
`lake` then takes the pinned toolchain by itself.

The quoted times are for two cores of an Intel Xeon at 2.1 GHz with 7 GB of RAM.
CP-SAT results depend on the version, the seed and the number of threads, so the
archived schedule JSON files are the canonical inputs: every number in the tables
is recomputed from them, not from a new search.

## How to get the tables again

Run the commands inside `code/`, because the scripts use relative paths to the
JSON files. The variable `CC_SCHED3` or `CC_SCHED5` selects a schedule file
other than the default for each script that builds a colour-code circuit
(`run_mitm.py`, `cc_physical.py`, `lean_cert.py`). The defaults are
`schedule_d3.json` (C3-A), `schedule_d5.json` (A) and `schedule_d7.json`.

| Table row | Command |
|---|---|
| Colour code d = 3, C3-A, Z and X | `python3 run_mitm.py cc 3 2 3 5 Z` and `... X` |
| C3-B | `CC_SCHED3=schedule_d3_dcirc3.json python3 run_mitm.py cc 3 2 3 5 Z` and `... X` |
| C3-C | `CC_SCHED3=schedule_d3_C.json python3 run_mitm.py cc 3 2 3 5 Z` and `... X` |
| d = 5, the first CP-SAT row | `CC_SCHED5=schedule_d5_first.json python3 run_mitm.py cc 5 2 4 5 Z` |
| d = 5, schedule A, Z and X | `python3 run_mitm.py cc 5 2 4 5 Z` and `... X` |
| d = 5, schedule B | `CC_SCHED5=schedule_d5_n1best.json python3 run_mitm.py cc 5 2 4 5 Z` and `... X` |
| d = 7, small n_l | `python3 run_mitm.py cc 7 2 2 5 Z` and `python3 run_mitm.py cc 7 2 1 5 X` |
| Surface code d = 3 and d = 5 | `python3 run_mitm.py sc 3 2 3 5 Z` (and `X`), `python3 run_mitm.py sc 5 2 3 5 Z` |
| Mid-SWAP row, linearized | `python3 env_rc.py sc 3 2 2 mid Z` |
| Mid-SWAP row, physical | `python3 phys_rc.py sc 3 2 2 mid Z` |
| Split schedule (Section 4.3) | `python3 split_verify.py` |
| Physical frontiers at d = 3 | `python3 cc_physical.py cc 3 2 2 Z` (and `X`) for C3-A; `CC_SCHED3=<file> python3 cc_physical.py cc 3 2 3 Z` (and `X`) for C3-B and C3-C |

The arguments of `run_mitm.py` are: kind (`cc` or `sc`), distance, rounds,
maximum n_l, maximum weight, memory basis.

### The exhaustive d = 3 enumeration

Run these from inside `code/`:

    gcc -O3 -march=native -fopenmp -o d3c/d3enum d3c/d3enum.c
    (cd d3c && ./d3enum -t 2 -o d3_both3_vals.txt -s d3_sample_k89000.txt -k 89000)
    python3 d3c/tojson.py tojson < d3c/d3_both3_vals.txt > d3c/d3_both3.jsonl

The enumeration takes about 207 s on two idle cores and prints the four counts; the
parentheses keep your shell in `code/`. A second run from a fresh compile, on the same machine with
the same compiler, gave the same counts and the same set of 178,560 schedules. `tojson.py` reads standard input
and writes the JSON form; `code/d3c/d3_both3.jsonl.gz` holds that output as it was
made, so instead of the last two steps you can `gunzip -k d3c/d3_both3.jsonl.gz`.
`code/d3c/README.md` gives the method, the counts and all the validations.

Two more programs in `code/d3c/` support the cross-checks of Section 3.3:
`d3enum_all.c` writes out **every** valid schedule (not only those that pass the
weight-2 check), for the sub-case comparisons, and `symmetry_check.py` shows that
the set of 178,560 schedules is closed under the symmetry group of the layout.
The sub-case files that these commands make (for example `sub_all.txt`, about
55 MB) are intermediate results and are not in the archive; the commands in the
paper make them again.

Checks, also from inside `code/` (the scripts in `d3c/` find their own folder, so
they also run from inside `d3c/`; unpack the sample first with
`gunzip -k d3c/d3_sample_k89000.txt.gz`):

    python3 count_d3_exact.py                              # separate total by tensor contraction (no code shared with the enumerator)
    python3 d3c/validate_py.py d3c/d3_sample_k89000.txt          # C against the Python checker (all 5,255)
    python3 d3c/solver_check2.py d3c/d3_sample_k89000.txt 50     # C against the exact solver
    python3 d3_eval_test.py 0 40                           # Python checker against the frame model
    python3 rep_indep_test.py schedule_d3_C.json 3 2 3     # the frontier does not depend on the logical representative
    python3 n1best_verify.py                               # the d = 5 schedule B witness
    python3 d3_n1scan.py d3c/d3_both3.jsonl                # the n_l = 1 pass (about 50 minutes)

### The schedule searches

These are not needed for the tables; their results are the JSON files. The searches
use CP-SAT, whose trajectory depends on the solver version and the thread count, so a
re-run finds valid schedules but not necessarily the same ones, after the same
number of iterations; the archived JSON files are the canonical schedules.

    python3 cc_schedsearch.py 5 106        # schedule A
    python3 cc_sched5b.py <iters> <seed>   # schedule B (188 iterations in our run)
    python3 cegar_sched.py 7 6 <iters> <seed>   # d = 7 (200 iterations in our run)
    python3 cc_split.py 5 80 7 static      # the random CSS-split sample
    python3 cegar_split.py 5 4 <iters> <seed>   # the split layout (99 iterations in our run)
    python3 cegar_split_n1.py <iters> <seed> <tmax>   # n_l-aware split search (267 iterations in our run)
    KSET=2 python3 cegar_own.py 5 5 <iters> <seed> 7   # the own-face-splitting heuristic at depth 7
    KSET=2 python3 cegar_own.py 5 5 1 0 6  # its infeasibility at depth 6
    python3 cc_midswap.py 5 60 7           # colour-code Mid-SWAP (seed 7, as in the paper)
    python3 cc_midswap.py 3 20 7

## The Lean certificates

    cd lean && lake build

This builds all twelve certificate files and prints `#print axioms` for
representative theorems. For the axioms of all 168 theorems, run
`lake env lean Loss/AxiomSweep.lean` after the build. It takes about 40 to 50 minutes on two cores;
CC5, CC5B and CC5BX take most of that. The axioms must be `propext`,
`Classical.choice`, `Quot.sound` and one `native_decide` axiom per theorem.
There must be no `sorryAx` and no axiom of our own. `lean/AXIOMS.txt` holds the
output of that sweep over all 168 theorems (18 December 2026); a clean build of this
release completed the same day (33 jobs).

Each certificate file can be made again from its schedule JSON with
`code/lean_cert.py`, so that the `.lean` files can be compared with the archived
JSON:

    cd code && CC_SCHED5=schedule_d5_n1best.json python3 lean_cert.py cc 5 2 4 CC5B

By default this writes into `../lean/Loss/`; set `LEAN_OUT` to write elsewhere.
`lean/README.md` gives the theorem kinds and the trusted base.

## How to check that the files are complete

`SHA256SUMS` holds a checksum for every file of this archive. To check them:

    sha256sum -c SHA256SUMS

Make the file again after any change:

    find . -type f ! -name SHA256SUMS ! -path './.git/*' -print0 | sort -z \
        | xargs -0 sha256sum > SHA256SUMS

## Licence

The code, the data and the Lean sources are under the MIT licence. The paper and
this documentation are under CC BY 4.0. `LICENSE` says which applies to what. No
third-party code or data is included.

## How to cite

`CITATION.cff` holds the citation data. Cite the paper; cite the archive by its
DOI if you use the code.

## Disclosure

The author is an independent researcher, not an academic. This work was done
with the help of AI systems. Claude (Anthropic) derived the arguments, wrote the
code, ran the computations and drafted the text; Gemini (Google) read every draft as an adversarial
reviewer. Every tabulated frontier, enumeration count and numerical bound is
computed by the archived scripts or certified in Lean, as the paper states row by
row; the paper's analytical statements (in its Sections 2 and 4.1) rest on the
arguments given there. The references were gathered with AI help, and
each one was then checked against the published record; the record of those
checks is `REFERENCES_CHECKED.md`. The author directed the work and is answerable
for it: if an error is found, he will correct it or withdraw the claim. This work
has not been peer reviewed, and no independent human researcher has yet audited
the Lean files or re-run the code.

## Before you run the d3c commands

Two points that a reader meets at once:

1. The data files in `code/d3c/` are gzipped to keep the archive small. Unpack them first:
   `gunzip -k code/d3c/*.gz`. Every command in the paper and in `code/d3c/README.md`
   names the plain file.
2. The scripts in `code/d3c/` put `'..'` on the Python path, so run them from inside
   `code/d3c/`, not from `code/`. The scripts in `code/` itself run from inside `code/`.
