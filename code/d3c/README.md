# Exhaustive enumeration of the depth-6 two-ancilla schedules at d = 3

This folder holds the C enumerator that lists all valid depth-6 two-ancilla
schedules of the distance-3 triangular colour code, and tests each one for a
weight-2 undetectable logical error in the two-round circuit.

## Why a C program

The CP-SAT all-solutions route (`../d3_all.py all`) gives the same schedules,
but it is too slow: in 3.7 hours it emitted 36 million schedules of the
468,433,740 that exist. The C program does the full set in 207 s on two idle cores.

## What a valid schedule is

Faces F0 = {1,2,3,4}, F1 = {0,1,3,5}, F2 = {3,4,5,6}; qubit 3 is in all three
faces. There are six check ancillas, an X-check and a Z-check for each face.
Each ancilla uses each qubit of its face one time, at a layer in 0 to 5. Two
conditions apply:

1. No qubit is used two times in one layer, across all six ancillas.
2. For each pair of an X-check f and a Z-check g with shared qubits S (f = g
   included), the number of qubits q in S with x_f(q) < z_g(q) is even. This is
   the commutation condition.

## How the program works

`d3enum.c` assigns the layers ancilla by ancilla and qubit by qubit
(`rec()`), and prunes as soon as a condition can fail: the layer conflicts at
each assignment, and the parity of a pair as soon as both of its checks are
complete (`parity_ok()`). At a leaf (`leaf()`) it calls `has_w2()` for the
Z-memory and for the X-memory. The work is divided over the 360 injective maps
of the first ancilla (the X-check of F0) with OpenMP, one task for each map.

`has_w2()` is a port of `has_w2` in `../d3_all.py`, with the same two fault
patterns and the same detector evaluation (`evaluate()`): two rounds, the
detector chain d0, d1, d2 for each face, and a logical flip when the total
parity of the final errors is odd. Pattern (A) is a length-2 suffix hook of one
X-ancilla plus one single data error, with the optional readout flip of a
Z-check. Pattern (B) is a length-2 suffix of one X-ancilla plus a length-3
suffix of a different X-ancilla. The X-memory is the dual circuit.

## Results

```
total 468,433,740   Z >= 3: 5,550,768   X >= 3: 5,550,768   both >= 3: 178,560
```

The first run took 390 s on two cores that were shared with other jobs. A second run
from a fresh compile, on the same machine with the same compiler and two idle cores, took 206.6 s and gave the same three counts and
the same set of 178,560 schedules (0 differences).

"Z >= 3" means that the Z-memory has no weight-2 undetectable logical, that is
D_env(0) = 3. The two counts are equal, as the duality of the code demands.

## How it was validated

1. **Separate total (no code shared with the enumerator).** `../count_d3_exact.py` counts the valid schedules by
   a tensor contraction over the shared-qubit layers. It uses none of the
   enumerator's code and gives 468,433,740, the same number.
2. **The Python checker.** `validate_py.py d3_sample_k89000.txt` gives the
   C verdicts and `d3_all.has_w2` for all 5,255 schedules of the sample of the
   reproduction run (every 89,000th by hash), in both memories: 0 mismatches.
   An earlier sample of 5,257 schedules, from a run with a different sample
   period, gave 0 mismatches on 5,000 of them.
3. **The exact solver.** `solver_check.py` scores 100 schedules that the C
   program rates at 3 in both memories with `cc_schedsearch.score`: 0
   mismatches. `solver_check2.py d3_sample_k89000.txt 50` does the same for
   schedules of all four verdict classes (153 schedules): 0 mismatches; the
   earlier sample gave 147 schedules, also with 0 mismatches.
4. **The CP-SAT output.** All 14,638 schedules that the CP-SAT run had emitted
   with D_env(0) = 3 in both memories are in the C program's set
   (`d3_both3_vals.txt`).
5. The Python checker itself agrees with the Pauli-frame replica on 16000
   insertion sets over 40 schedules (`../d3_eval_test.py 0 40`).

## Commands

```
gcc -O3 -march=native -fopenmp -o d3enum d3enum.c
./d3enum -t 2 -o d3_both3_vals.txt -s d3_sample_k89000.txt -k 89000
python3 tojson.py tojson < d3_both3_vals.txt > d3_both3.jsonl
python3 ../count_d3_exact.py
python3 validate_py.py d3_sample_k89000.txt
python3 solver_check2.py d3_sample_k89000.txt 50
```

`./d3enum -c` reads 24 layer values for each line from stdin and prints the two
verdicts, for a check of one schedule.

## File formats

`d3_both3_vals.txt`: one line for each schedule with D_env(0) = 3 in both
memories, 24 layer values: the six ancillas in the order a = 0 to 5, where the kind is
X for an even a and Z for an odd a, and the face is a divided by 2; each
ancilla gives the layers of its four face qubits, in the face order. `tojson.py` makes the JSON layer format
of `d3_all.py` from it. `d3_sample_k89000.txt` adds the two verdicts (1 = a
weight-2 logical exists) to each sampled line.

## The n_l = 1 pass

`../d3_n1scan.py d3_both3.jsonl` computes D_env(1) exactly in both memories for all
178,560 schedules that reach D_env(0) = 3 in both memories (two processes, 50 minutes).

| D_env(1), (Z-memory, X-memory) | Count | Share |
|---|---|---|
| (2, 2) | 38,400 | 21.5% |
| (2, 1) | 54,324 | 30.4% |
| (1, 2) | 54,324 | 30.4% |
| (1, 1) | 31,512 | 17.6% |

The value 2 is the largest that the bound D_env(n_l) <= d - n_l allows at n_l = 1. The
two mixed counts are equal, as the duality of the code demands, and the four counts sum
to 178,560. The two halves of the input file gave identical histograms. Schedule C3-C is
one of the 38,400.

## Symmetry closure

`symmetry_check.py d3_both3_vals.txt` applies the six permutations of the seven
qubits that permute the three faces, and the X-Z duality, to each of the 178,560
schedules and tests that the image is in the set. All twelve maps keep the set:
0 schedules fall outside it. The group has order 12, so the set is a union of
orbits: 14,880 orbits, every one of them of the full size 12, and 178,560 = 12 x 14,880.
