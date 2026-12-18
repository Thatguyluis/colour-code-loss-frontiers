/-
Loss.Engine: Pauli-frame (X-type) replica of the envelope loss model for a static CSS syndrome-extraction
circuit, Z-memory.  Checks claims of the form  D_env(A) = w  (minimum number of fault groups with all visible
detectors zero and the logical flipped, after projecting out the free variables of the loss model).

Bit vectors are Nat (arbitrary precision).  Columns are rows of the GF(2) system: detector bits plus one
logical bit (highest bit).
-/
import Std.Data.HashMap
namespace Loss
open Std

structure Circuit where
  n : Nat                                   -- data qubits 0..n-1
  nq : Nat                                  -- all qubits
  ops : Array (Nat × Nat × Nat)             -- (0,a,_) reset a; (1,c,t) CX; (2,q,k) MZ q key k; (3,q,k) MX q key k
  locs : Array (Nat × Nat × Nat × Nat × Nat) -- (kind,pos,qubit,group,round): kind 0 F, 1 G, 2 D-slot, 3 toggle
  dets : Array (Array Nat)                  -- detector = XOR of keys
  keyQubit : Array Nat
  keyRound : Array Int                      -- -1 for final data readout keys
  logicalX : Array Nat
  xchecks : Array (Array Nat)

def testBit (v : Nat) (i : Nat) : Bool := (v >>> i) &&& 1 == 1
def bitOf (i : Nat) : Nat := 1 <<< i

/-- Propagate X insertions (pos, qubit) through the ops; return record bitmask over measurement keys. -/
def propagate (c : Circuit) (ins : List (Nat × Nat)) : Nat := Id.run do
  let mut frame : Nat := 0
  let mut recv : Nat := 0
  for i in [0:c.ops.size] do
    for (p, q) in ins do
      if p == i then frame := frame ^^^ bitOf q
    let (t, a, b) := c.ops[i]!
    if t == 0 then
      if testBit frame a then frame := frame ^^^ bitOf a
    else if t == 1 then
      if testBit frame a then frame := frame ^^^ bitOf b
    else if t == 2 then
      if testBit frame a then recv := recv ^^^ bitOf b
    -- t == 3 (MX): X frames do not flip an X measurement
  return recv

/-- Records of all locations (one insertion each) and of the lambda insertion. -/
structure Pre where
  recs : Array Nat
  lamRec : Nat
  dkey : Array Nat          -- data qubit -> key id of its final readout

def precompute (c : Circuit) : Pre := Id.run do
  let recs := c.locs.map (fun (_, p, q, _, _) => propagate c [(p, q)])
  let lamRec := propagate c (c.logicalX.toList.map (fun q => (0, q)))
  let mut dkey : Array Nat := Array.replicate c.n 0
  for k in [0:c.keyQubit.size] do
    if c.keyRound[k]! == -1 then dkey := dkey.set! (c.keyQubit[k]!) k
  return { recs := recs, lamRec := lamRec, dkey := dkey }

def parity (v : Nat) : Bool := Id.run do
  let mut x := v; let mut p := false
  while x != 0 do
    p := !p; x := x &&& (x - 1)
  return p

/-- Row vector of a record: detector bits, plus logical bit (bit ndet) = parity of final readouts on sup. -/
def rowvec (c : Circuit) (_pre : Pre) (supMask : Nat) (rec : Nat) : Nat := Id.run do
  let mut v : Nat := 0
  for i in [0:c.dets.size] do
    let mut b := false
    for k in c.dets[i]! do
      if testBit rec k then b := !b
    if b then v := v ^^^ bitOf i
  if parity (rec &&& supMask) then v := v ^^^ bitOf c.dets.size
  return v

/-- GF(2) reduction basis keyed by highest bit. -/
abbrev Basis := HashMap Nat Nat

/-- Normal form modulo span(B): clear every pivot bit.  With B in RREF this is a linear map with kernel span(B). -/
def reduce (B : Basis) (v : Nat) : Nat :=
  B.fold (fun acc p w => if testBit acc p then acc ^^^ w else acc) v

/-- Insert keeping the basis fully reduced (every pivot bit cleared from all other basis vectors), so that
`reduce` is a linear normal form: reduce (x ^^^ y) = reduce x ^^^ reduce y. -/
def addToBasis (B : Basis) (v : Nat) : Basis :=
  let r := reduce B v
  if r == 0 then B else
    let p := r.log2
    let B' := B.fold (fun acc k w => acc.insert k (if testBit w p then w ^^^ r else w)) ({} : Basis)
    B'.insert p r

/-- Check that `sup` is a Z-logical representative: even overlap with every X check, odd with logicalX, and
disjoint from the lost data qubits. -/
def validSup (c : Circuit) (sup : Array Nat) (lostData : List Nat) : Bool := Id.run do
  let mut m : Nat := 0
  for q in sup do m := m ^^^ bitOf q
  for q in lostData do
    if testBit m q then return false
  for f in c.xchecks do
    let mut p := false
    for q in f do if testBit m q then p := !p
    if p then return false
  let mut p := false
  for q in c.logicalX do if testBit m q then p := !p
  return p

/-- GF(2) solve: a Z-logical support avoiding the lost data qubits (even overlap with X checks, odd with
logicalX, zero on lost qubits).  Returns #[] if none exists.  Rows are (mask, rhs) over the unknown qubits. -/
def solveLogical (c : Circuit) (lost : List Nat) : Array Nat := Id.run do
  let mut rows : Array (Nat × Bool) := #[]
  let mut lostMask : Nat := 0
  for q in lost do lostMask := lostMask ^^^ bitOf q
  let keep : Nat := (bitOf c.n - 1) ^^^ lostMask
  for f in c.xchecks do
    let mut m : Nat := 0
    for q in f do m := m ^^^ bitOf q
    rows := rows.push (m &&& keep, false)
  let mut lm : Nat := 0
  for q in c.logicalX do lm := lm ^^^ bitOf q
  rows := rows.push (lm &&& keep, true)
  -- elimination keyed by lowest set bit
  let mut piv : Array (Nat × Nat × Bool) := #[]   -- (pivot bit, mask, rhs)
  for (m0, r0) in rows do
    let mut m := m0; let mut r := r0
    for (pb, pm, pr) in piv do
      if testBit m pb then m := m ^^^ pm; r := r != pr
    if m == 0 then
      if r then return #[]
    else
      let pb := (m ^^^ (m &&& (m - 1))).log2   -- lowest set bit
      -- keep pivots reduced against the new row
      piv := piv.map (fun (qb, qm, qr) => if testBit qm pb then (qb, qm ^^^ m, qr != r) else (qb, qm, qr))
      piv := piv.push (pb, m, r)
  -- free variables := 0; pivot variable value = rhs xor (sum over other set bits, all 0) = rhs
  let mut sol : Nat := 0
  for (pb, _, pr) in piv do if pr then sol := sol ^^^ bitOf pb
  let mut out : Array Nat := #[]
  for q in [0:c.n] do if testBit sol q then out := out.push q
  return out

def supMaskOf (c : Circuit) (pre : Pre) (sup : Array Nat) : Nat := Id.run do
  let mut m : Nat := 0
  for q in sup do m := m ^^^ bitOf (pre.dkey[q]!)
  return m

/-- Lifetime = (qubit, round); data lifetimes have round -1. -/
structure Instance where
  target : Nat
  cols : Array Nat
  groups : Array Nat
  segOpts : Array (Array Nat)     -- per lost X-ancilla lifetime: toggle segment options (0 included)

def buildInstance (c : Circuit) (pre : Pre) (A : List (Nat × Int)) (sup : Array Nat) : Instance := Id.run do
  let lostData := A.filterMap (fun (q, r) => if r == -1 then some q else none)
  let lostAnc := A.filter (fun (_, r) => r != -1)
  let ndet := c.dets.size
  -- support mask over keys (final readout keys of sup)
  let mut supMask : Nat := 0
  for q in sup do supMask := supMask ^^^ bitOf (pre.dkey[q]!)
  let mut supQ : Nat := 0
  for q in sup do supQ := supQ ^^^ bitOf q
  -- free columns
  let mut B : Basis := {}
  let lamV := (rowvec c pre supMask pre.lamRec) ^^^ bitOf ndet
  B := addToBasis B lamV
  -- masked keys
  for k in [0:c.keyQubit.size] do
    let q := c.keyQubit[k]!; let r := c.keyRound[k]!
    let masked := (r == -1 && lostData.contains q) || (r != -1 && lostAnc.contains (q, r))
    if masked then
      let mut v : Nat := 0
      for i in [0:ndet] do
        if (c.dets[i]!).contains k then v := v ^^^ bitOf i
      if r == -1 && testBit supQ q then v := v ^^^ bitOf ndet
      B := addToBasis B v
  -- D-slot columns of lost data, toggle lists of lost X-ancillas
  let mut togs : Array ((Nat × Int) × Array Nat) := #[]
  let mut cols : Array Nat := #[]
  let mut groups : Array Nat := #[]
  for i in [0:c.locs.size] do
    let (kind, _, q, _, r) := c.locs[i]!
    if kind == 2 then
      if lostData.contains q then B := addToBasis B (rowvec c pre supMask pre.recs[i]!)
    else if kind == 3 then
      if lostAnc.contains (q, (r : Int)) then
        let v := rowvec c pre supMask pre.recs[i]!
        match togs.findIdx? (fun (key, _) => key == (q, (r : Int))) with
        | some j => togs := togs.modify j (fun (key, arr) => (key, arr.push v))
        | none => togs := togs.push ((q, (r : Int)), #[v])
  -- weighted columns (after the basis is complete)
  let mut i := 0
  while i < c.locs.size do
    let (kind, _, _, g, _) := c.locs[i]!
    if kind == 0 then
      cols := cols.push (reduce B (rowvec c pre supMask pre.recs[i]!)); groups := groups.push g; i := i + 1
    else if kind == 1 then
      -- grouped pair: columns i and i+1 share the group; add a, b, a^b
      let va := rowvec c pre supMask pre.recs[i]!
      let vb := rowvec c pre supMask pre.recs[i+1]!
      cols := cols.push (reduce B va); groups := groups.push g
      cols := cols.push (reduce B vb); groups := groups.push g
      cols := cols.push (reduce B (va ^^^ vb)); groups := groups.push g
      i := i + 2
    else i := i + 1
  let mut segOpts : Array (Array Nat) := #[]
  for (_, tv) in togs do
    let mut opts : Array Nat := #[0]
    -- 0-or-2 toggles at any two slots: the DIFFERENCE of two loss realizations (loss after k1 vs after k2 gates,
    -- each a free prefix kick) is an interior interval, and the decoder does not know the loss time, so all
    -- pairs are needed (a prefix-only model would be unsound for the two-scenario decodability condition).
    for a in [0:tv.size] do
      for b in [a+1:tv.size] do
        opts := opts.push (reduce B (tv[a]! ^^^ tv[b]!))
    segOpts := segOpts.push opts
  return { target := reduce B (bitOf ndet), cols := cols, groups := groups, segOpts := segOpts }

/-- All XOR-combinations of one option per segment list. -/
def segTargets (t : Nat) (segs : Array (Array Nat)) : Array Nat := Id.run do
  let mut cur : Array Nat := #[t]
  for opts in segs do
    let mut nxt : Array Nat := #[]
    for x in cur do
      for o in opts do nxt := nxt.push (x ^^^ o)
    cur := nxt
  return cur

/-- Pair table: XOR of two columns from different groups -> one representative pair. -/
def pairTable (I : Instance) : HashMap Nat (Array (Nat × Nat)) := Id.run do
  let mut P : HashMap Nat (Array (Nat × Nat)) := {}
  for j in [0:I.cols.size] do
    for k in [j+1:I.cols.size] do
      if I.groups[j]! != I.groups[k]! then
        let s := I.cols[j]! ^^^ I.cols[k]!
        P := P.insert s ((P.getD s #[]).push (j, k))
  return P

/-- Minimum weight <= wmax (wmax <= 4) of a solution for target t; none if no solution of weight <= wmax. -/
def minWeight (I : Instance) (P : HashMap Nat (Array (Nat × Nat))) (t : Nat) (wmax : Nat) : Option Nat := Id.run do
  if t == 0 then return some 0
  if wmax < 1 then return none
  if I.cols.contains t then return some 1
  if wmax < 2 then return none
  if P.contains t then return some 2
  if wmax < 3 then return none
  for j in [0:I.cols.size] do
    match P.get? (t ^^^ I.cols[j]!) with
    | some ps =>
      for (a, b) in ps do
        if I.groups[a]! != I.groups[j]! && I.groups[b]! != I.groups[j]! then return some 3
    | none => pure ()
  if wmax < 4 then return none
  for (s, ps) in P.toList do
    match P.get? (t ^^^ s) with
    | some qs =>
      for (a, b) in ps do
        for (c, d) in qs do
          let ga := I.groups[a]!; let gb := I.groups[b]!; let gc := I.groups[c]!; let gd := I.groups[d]!
          if ga != gc && ga != gd && gb != gc && gb != gd then return some 4
    | none => pure ()
  return none

/-- D_env(A) restricted to weights <= wmax: minimum over segment choices. -/
def dEnv (c : Circuit) (pre : Pre) (A : List (Nat × Int)) (sup : Array Nat) (wmax : Nat) : Option Nat := Id.run do
  let I := buildInstance c pre A sup
  let ts := segTargets I.target I.segOpts
  -- cheap passes first
  let mut best : Option Nat := none
  for t in ts do if t == 0 then return some 0
  if wmax < 1 then return none
  for t in ts do if I.cols.contains t then return some 1
  if wmax < 2 then return none
  let P := pairTable I
  for t in ts do
    match minWeight I P t wmax with
    | some w => match best with
      | some b => if w < b then best := some w
      | none => best := some w
    | none => pure ()
  return best

/-- Witness check: explicit location indices (into cols) XOR to a segment target. -/
def witnessOK (c : Circuit) (pre : Pre) (A : List (Nat × Int)) (sup : Array Nat) (ws : List Nat) : Bool := Id.run do
  let I := buildInstance c pre A sup
  let mut v : Nat := 0
  let mut gs : List Nat := []
  for j in ws do
    v := v ^^^ I.cols[j]!
    if gs.contains (I.groups[j]!) then return false
    gs := I.groups[j]! :: gs
  let ts := segTargets I.target I.segOpts
  return ts.contains v

/-- All k-subsets of a list. -/
partial def subsets (k : Nat) (xs : List α) : List (List α) :=
  if k == 0 then [[]] else
  match xs with
  | [] => []
  | x :: rest => (subsets (k-1) rest).map (x :: ·) ++ subsets k rest

/-- Final-erasure check: a lost-data set with no avoiding Z-logical (handled by caller supplying sup = #[] and
flag).  Lower-bound certificate for one n_l: for every lost set A of size nl, with the supplied sup function,
no solution of weight <= wmax exists (or sup invalid is treated as failure). -/
def lowerBound (c : Circuit) (pre : Pre) (lifetimes : List (Nat × Int)) (nl : Nat)
    (supOf : List Nat → Array Nat) (wmax : Nat) : Bool := Id.run do
  for A in subsets nl lifetimes do
    let lostData := A.filterMap (fun (q, r) => if r == -1 then some q else none)
    let sup := supOf lostData
    if !(validSup c sup lostData) then return false
    match dEnv c pre A sup wmax with
    | some _ => return false
    | none => pure ()
  return true

end Loss
