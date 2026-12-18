/-
Loss.Build: build the two-round extraction circuit (ops, fault locations, measurement keys, detectors) inside
Lean from the schedule alone, so that the certificate does not depend on Python-exported tables.
Schedule entry: (kind, face, dataQubit, layer) with kind 0 = X check, 1 = Z check.  Ancilla numbering:
X-ancilla of face i is n + i, Z-ancilla of face j is n + F + j.  Mirrors framemodel.build_ops.
-/
import Loss.Engine
namespace Loss

structure Spec where
  n : Nat
  sched : Array (Nat × Nat × Nat × Nat) -- (kind, face, qubit, layer)
  layers : Nat
  rounds : Nat
  logicalX : Array Nat
  xfaces : Array (Array Nat)           -- X-check supports (for validSup); = faces for the colour code
  zfaces : Array (Array Nat)           -- Z-check supports (detectors)

/-- Dual spec: swap check kinds (0 <-> 1); X-checks and Z-checks keep their face lists. -/
def Spec.dual (s : Spec) : Spec :=
  { s with sched := s.sched.map (fun (k, f, q, l) => (1 - k, f, q, l)) }

def buildCircuit (s : Spec) : Circuit := Id.run do
  let n := s.n; let F := s.xfaces.size
  let xanc := fun (i : Nat) => n + i
  let zanc := fun (j : Nat) => n + F + j
  let nq := n + 2 * F
  let mut ops : Array (Nat × Nat × Nat) := #[]
  let mut locs : Array (Nat × Nat × Nat × Nat × Nat) := #[]
  let mut keyQubit : Array Nat := #[]
  let mut keyRound : Array Int := #[]
  -- key ids: assigned in order of measurement ops; we record (kind, face, round) -> id in an array lookup
  let mut zkey : Array (Array Nat) := Array.replicate s.rounds (Array.replicate F 0)   -- zkey[r][j]
  let mut gid := 0
  for q in [0:n] do
    locs := locs.push (0, 0, q, 1000000 + locs.size, 0)
    locs := locs.push (2, 0, q, 0, 0)
  for r in [0:s.rounds] do
    -- resets
    for i in [0:F] do
      ops := ops.push (0, xanc i, 0)
      locs := locs.push (3, ops.size, xanc i, 0, r)            -- toggle slot 0 after RX
    for j in [0:F] do
      ops := ops.push (0, zanc j, 0)
      locs := locs.push (0, ops.size, zanc j, 1000000 + locs.size, 0)   -- prep flip after R
    -- gates layer by layer
    for l in [0:s.layers] do
      for (k, f, q, lay) in s.sched do
        if lay == l then
          let a := if k == 0 then xanc f else zanc f
          locs := locs.push (2, ops.size, q, 0, 0)               -- data slot before the CX
          if k == 0 then ops := ops.push (1, a, q) else ops := ops.push (1, q, a)
          locs := locs.push (1, ops.size, a, gid, 0)              -- grouped faults after the CX
          locs := locs.push (1, ops.size, q, gid, 0)
          gid := gid + 1
          if k == 0 then locs := locs.push (3, ops.size, a, 0, r)  -- toggle after the CX
    -- measurements: X ancillas (MX), then Z ancillas (MZ, with readout flip before)
    for i in [0:F] do
      let key := keyQubit.size
      keyQubit := keyQubit.push (xanc i); keyRound := keyRound.push (Int.ofNat r)
      ops := ops.push (3, xanc i, key)
    for j in [0:F] do
      locs := locs.push (0, ops.size, zanc j, 1000000 + locs.size, 0)   -- readout flip before MZ
      let key := keyQubit.size
      keyQubit := keyQubit.push (zanc j); keyRound := keyRound.push (Int.ofNat r)
      zkey := zkey.set! r ((zkey[r]!).set! j key)
      ops := ops.push (2, zanc j, key)
  -- final data readout
  let mut dkey : Array Nat := Array.replicate n 0
  for q in [0:n] do
    locs := locs.push (0, ops.size, q, 1000000 + locs.size, 0)
    locs := locs.push (2, ops.size, q, 0, 0)
    let key := keyQubit.size
    keyQubit := keyQubit.push q; keyRound := keyRound.push (-1)
    dkey := dkey.set! q key
    ops := ops.push (2, q, key)
  -- detectors
  let mut dets : Array (Array Nat) := #[]
  for r in [0:s.rounds] do
    for j in [0:F] do
      if r == 0 then dets := dets.push #[(zkey[0]!)[j]!]
      else dets := dets.push #[(zkey[r]!)[j]!, (zkey[r-1]!)[j]!]
  for j in [0:F] do
    let mut d : Array Nat := #[(zkey[s.rounds - 1]!)[j]!]
    for q in s.zfaces[j]! do d := d.push (dkey[q]!)
    dets := dets.push d
  return { n := n, nq := nq, ops := ops, locs := locs, dets := dets, keyQubit := keyQubit,
           keyRound := keyRound, logicalX := s.logicalX, xchecks := s.xfaces }

/-- All lifetimes of the built circuit: data atoms (round -1) and every ancilla in every round. -/
def lifetimesOf (s : Spec) : List (Nat × Int) :=
  let F := s.xfaces.size
  (List.range s.n).map (fun q => (q, (-1 : Int))) ++
  ((List.range s.rounds).flatMap (fun r => (List.range (2 * F)).map (fun a => (s.n + a, (Int.ofNat r)))))

end Loss

namespace Loss
/-- Schedule validity: every (kind, face) gate touches each qubit of its face exactly once at a layer < layers;
no ancilla and no data qubit is used twice in one layer; and the commutation condition: for every X-check f and
Z-check g, the number of shared qubits on which the X gate precedes the Z gate is even. -/
def validSchedule (s : Spec) : Bool := Id.run do
  let F := s.xfaces.size
  if s.zfaces.size != F then return false
  -- layer lookup: layerOf kind face q, or none
  let find := fun (k f q : Nat) => (s.sched.filter (fun (k', f', q', _) => k' == k && f' == f && q' == q))
  for k in [0:2] do
    for f in [0:F] do
      let face := if k == 0 then s.xfaces[f]! else s.zfaces[f]!
      -- each qubit of the face exactly once, layer < layers
      for q in face do
        let hits := find k f q
        if hits.size != 1 then return false
        let (_, _, _, l) := hits[0]!
        if l >= s.layers then return false
      -- every schedule entry of (k, f) is in the face
      for (k', f', q', _) in s.sched do
        if k' == k && f' == f && !(face.contains q') then return false
      -- distinct layers within the check
      let ls := (s.sched.filter (fun (k', f', _, _) => k' == k && f' == f)).map (fun (_, _, _, l) => l)
      for i in [0:ls.size] do
        for j in [i+1:ls.size] do
          if ls[i]! == ls[j]! then return false
  -- no data qubit twice in one layer
  for l in [0:s.layers] do
    let qs := (s.sched.filter (fun (_, _, _, l') => l' == l)).map (fun (_, _, q, _) => q)
    for i in [0:qs.size] do
      for j in [i+1:qs.size] do
        if qs[i]! == qs[j]! then return false
  -- commutation condition
  for f in [0:F] do
    for g in [0:F] do
      let mut cnt := 0
      for q in s.xfaces[f]! do
        if (s.zfaces[g]!).contains q then
          let lx := (find 0 f q)[0]!; let lz := (find 1 g q)[0]!
          if lx.2.2.2 < lz.2.2.2 then cnt := cnt + 1
      if cnt % 2 == 1 then return false
  return true
end Loss
