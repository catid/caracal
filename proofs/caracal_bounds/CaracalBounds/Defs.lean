/-
  CaracalBounds/Defs.lean
  Core zero-Mathlib (`Init`-only) mathematical definitions for `CARACAL_1.0`:
    1. `D4 × {±1}` 16-state discrete square & 64-bit board group action + top-2 tie-breaking
    2. Finite linear parent code `E <= GF(2)^64`, visibility masks, & translate-intersection
    3. `scoreAsymD4` 16x4 two-byte `lo/hi` split (`[-512, +512]`) & 4-term joint pip Walsh (`int16`)
    4. Verify-Then-Commit (`VTC`) `H0` union-bound false-alarm model & `+1/+1` bit `MIR|INV` hypothesis debit
    5. Multi-scale `M1`/`M3` 2D prefix-bounds check & exact additive suffix upper-bound (`rem_ub`) pruning
-/

namespace CaracalBounds

/-! ### 1. Bitboard & `Fin` Summation Primitives -/

/-- Exact Hamming weight (popcount) of a `w`-bit `BitVec`. -/
def bitVecPopcount {w : Nat} (v : BitVec w) : Nat :=
  (List.range w).foldl (fun acc i => acc + (if v.getLsbD i then 1 else 0)) 0

/-- Construct a `w`-bit `BitVec` from `f : Fin w → Bool` (`Init`-only bit constructor). -/
def bitVecOfFnAux (w : Nat) (f : Fin w → Bool) : (k : Nat) → k ≤ w → BitVec w
  | 0, _ => 0#w
  | k + 1, hk =>
      let prev := bitVecOfFnAux w f k (Nat.le_of_lt hk)
      if f ⟨k, hk⟩ then prev ||| (1#w <<< k) else prev

/-- Construct a `w`-bit vector whose bit `i < w` is `f ⟨i, hi⟩`. -/
def bitVecOfFn (w : Nat) (f : Fin w → Bool) : BitVec w :=
  bitVecOfFnAux w f w (Nat.le_refl w)

/-- Sum of `Nat`-valued weights over `Fin n`. -/
def sumFinNat {n : Nat} (f : Fin n → Nat) : Nat :=
  (List.finRange n).foldl (fun acc i => acc + f i) 0

/-- Sum of `Int`-valued weights over `Fin n`. -/
def sumFinInt {n : Nat} (f : Fin n → Int) : Int :=
  (List.finRange n).foldl (fun acc i => acc + f i) 0

/-! ### 2. `D4 × {±1}` 16-State Discrete Square & 64-Bit Action (`src/caracal/internal.hpp`, `src/caracal/nested/code.hpp`) -/

/-- One clockwise quarter-turn `(x, y) |-> (n - 1 - y, x)` on `Fin n × Fin n` (`src/caracal/nested/code.hpp:35-39`). -/
def d4RotOnce {n : Nat} (p : Fin n × Fin n) : Fin n × Fin n :=
  (⟨n - 1 - p.2.val, by have := p.2.isLt; omega⟩, p.1)

/-- Iterate `t` quarter-turns on `Fin n × Fin n`. -/
def d4RotIter {n : Nat} : Nat → Fin n × Fin n → Fin n × Fin n
  | 0, p => p
  | t + 1, p => d4RotOnce (d4RotIter t p)

/-- Horizontal mirror `(x, y) |-> (n - 1 - x, y)` on `Fin n × Fin n` (`src/caracal/nested/code.hpp:32-33`). -/
def d4MirX {n : Nat} (p : Fin n × Fin n) : Fin n × Fin n :=
  (⟨n - 1 - p.1.val, by have := p.1.isLt; omega⟩, p.2)

/-- Dihedral `D4` action `g in 0..7` (`bit 2`: mirror X first; `bits 0..1`: quarter-turns,
    `src/caracal/nested/code.hpp:31-41`). -/
def d4Act {n : Nat} (g : Fin 8) (p : Fin n × Fin n) : Fin n × Fin n :=
  let p0 := if g.val / 4 == 1 then d4MirX p else p
  d4RotIter (g.val % 4) p0

/-- Group inverse in `D4`: reflections (`g >= 4`) are involutions; rotations invert via `(-g) mod 4`
    (`src/caracal/nested/code.hpp:42`). -/
def d4Inverse (g : Fin 8) : Fin 8 :=
  if g.val / 4 == 1 then g
  else ⟨(4 - (g.val % 4)) % 4, by omega⟩

/-- `8 × 8` cell rotation index `rotCell8(i) = (i % 8) * 8 + (7 - i / 8)` (`src/caracal/internal.hpp:494`). -/
def rotCell8 (i : Fin 64) : Fin 64 :=
  ⟨(i.val % 8) * 8 + (7 - i.val / 8), by have := i.isLt; omega⟩

/-- `8 × 8` cell horizontal-mirror index `(7 - i % 8) + 8 * (i / 8)` (`src/caracal/internal.hpp:505`). -/
def mirCell8 (i : Fin 64) : Fin 64 :=
  ⟨(7 - i.val % 8) + 8 * (i.val / 8), by have := i.isLt; omega⟩

/-- `90°` bitboard rotation `rotMask8` (`src/caracal/internal.hpp:495-500`). -/
def rotMask8 (w : BitVec 64) : BitVec 64 :=
  bitVecOfFn 64 (fun dst : Fin 64 =>
    -- `rotMask8` sets bit `rotCell8(src)` when `src` is set in `w`; inverse of `rotCell8` is `rotCell8^3`:
    let src : Fin 64 := rotCell8 (rotCell8 (rotCell8 dst))
    w.getLsbD src.val)

/-- Iterate `t` bitboard rotations. -/
def rotMask8Iter : Nat → BitVec 64 → BitVec 64
  | 0, w => w
  | t + 1, w => rotMask8 (rotMask8Iter t w)

/-- Horizontal-mirror bitboard `mirrorMask8` (`src/caracal/internal.hpp:501-507`). -/
def mirrorMask8 (w : BitVec 64) : BitVec 64 :=
  bitVecOfFn 64 (fun dst : Fin 64 => w.getLsbD (mirCell8 dst).val)

/-- Unsigned 8-state `D4` bitboard action (`tests/caracal_windows.cpp:80-85`). -/
def d4UnsignedAction (w : BitVec 64) (g : Fin 8) : BitVec 64 :=
  let w0 := if g.val / 4 == 1 then mirrorMask8 w else w
  rotMask8Iter (g.val % 4) w0

/-- Full 16-state `D4 × {±1}` signed-oriented bitboard action (`tests/caracal_windows.cpp:80-86`):
    `st = rot + 4 * mir + 8 * inv`. -/
def d4SignedAction (w : BitVec 64) (st : Fin 16) : BitVec 64 :=
  let u := d4UnsignedAction w ⟨st.val % 8, by omega⟩
  if st.val / 8 == 1 then ~~~u else u

/-! ### 3. Deterministic `D4 × {±1}` Top-2 Tie-Breaking (`src/caracal/fwht.hpp:56-77, 120-139`) -/

/-- Candidate evaluation `(score, canonicalId, state16)` in `D4 × {±1}` ML scoring. -/
structure D4Candidate where
  score : Int
  cid : Nat
  cst : Nat
  deriving DecidableEq

/-- Strict tie-breaking preference: higher `score` wins; equal `score` breaks ties by lowest `cid`,
    then lowest `cst` (`src/caracal/fwht.hpp:67-68, 128-130`). -/
def d4Prefers (cand cur : D4Candidate) : Bool :=
  if cur.score < cand.score then true
  else if cand.score == cur.score then
    if cand.cid < cur.cid then true
    else (cand.cid == cur.cid) && decide (cand.cst < cur.cst)
  else false

/-- Running top-2 accumulator `(winner?, runnerUp?)` matching `updateD4Top` / `updateAsymD4Top`. -/
structure D4Top2State where
  winner : Option D4Candidate
  nextScore : Option Int

def d4Top2Init : D4Top2State :=
  { winner := none, nextScore := none }

def optIntMax (a : Option Int) (b : Int) : Option Int :=
  match a with
  | none => some b
  | some v => some (max v b)

/-- Single-candidate top-2 update (`updateD4Top` / `updateAsymD4Top`, `src/caracal/fwht.hpp:67-76`). -/
def d4Top2Step (acc : D4Top2State) (cand : D4Candidate) : D4Top2State :=
  match acc.winner with
  | none => { winner := some cand, nextScore := none }
  | some win =>
      if d4Prefers cand win then
        { winner := some cand, nextScore := some win.score }
      else
        { winner := some win, nextScore := optIntMax acc.nextScore cand.score }

def d4Top2Run (cands : List D4Candidate) : D4Top2State :=
  cands.foldl d4Top2Step d4Top2Init

/-- Widened absolute correlation & polarity bit (`updateAsymD4Top`, `src/caracal/fwht.hpp:124-126` & `61-64`):
    widens signed 16-bit `val` to `Int` before negation and clears `cinv = 0` when `val == 0`. -/
def widenedMagAndInv (val : Int) : Int × Nat :=
  let sc := if val < 0 then -val else val
  let cinv := if val < 0 then 1 else 0
  (sc, cinv)

/-! ### 4. Linear Parent Code `E`, Rectangular Crop Masks & Translate-Intersection (`tests/caracal_windows.cpp`) -/

/-- Evaluate a 16-row binary generator `rows : Fin 16 → BitVec 64` at `u16 : BitVec 16`. -/
def evalParentCode (rows : Fin 16 → BitVec 64) (u16 : BitVec 16) : BitVec 64 :=
  (List.finRange 16).foldl
    (fun acc b => if u16.getLsbD b.val then acc ^^^ rows b else acc)
    0#64

/-- Contiguous `w × h` sub-rectangle bitmask on an `8 × 8` coarse grid (`tests/caracal_windows.cpp:124-130`). -/
def rectMask8 (x0 y0 w h : Nat) : BitVec 64 :=
  bitVecOfFn 64 (fun idx : Fin 64 =>
    let x := idx.val % 8
    let y := idx.val / 8
    decide (x0 ≤ x ∧ x < x0 + w ∧ y0 ≤ y ∧ y < y0 + h))

/-- `16 × 16` binary matrix-vector product over `GF(2)` (`rowMasks i` dotted with `u`). -/
def gf2MatVec16 (rowMasks : Fin 16 → BitVec 16) (u : BitVec 16) : BitVec 16 :=
  bitVecOfFn 16 (fun i : Fin 16 =>
    (bitVecPopcount (rowMasks i &&& u) % 2) == 1)

/-! ### 5. `scoreAsymD4` Two-Byte `lo/hi` Split & 4-Term Joint Pip Walsh (`src/caracal/fwht.hpp`, `src/caracal/mesh.cpp`) -/

/-- Exact 4-sample group correlation `s_g(nib)` (`buildAsymGroupLuts`, `src/caracal/fwht.hpp:111-112`). -/
def asymGroupSum (y0 y1 y2 y3 : Int) (nib : Fin 16) : Int :=
  (if Nat.testBit nib.val 0 then -y0 else y0) +
  (if Nat.testBit nib.val 1 then -y1 else y1) +
  (if Nat.testBit nib.val 2 then -y2 else y2) +
  (if Nat.testBit nib.val 3 then -y3 else y3)

/-- Unsigned low byte `uint8_t(uint16_t(int16_t(s)) & 0xFF)` = Euclidean remainder `s % 256 in [0..255]`. -/
def asymLoByte (s : Int) : Nat :=
  (s % 256).toNat

/-- Signed arithmetic high byte `int8_t(int16_t(s) >> 8)` = Euclidean floor quotient `s / 256`. -/
def asymHiByte (s : Int) : Int :=
  s / 256

/-- Recombine 16-group `sum_hi` (`int8_t`) and `sum_lo` (`uint16_t`) (`(int16_t(sum_hi) << 8) + sum_lo`,
    `src/caracal/fwht.hpp:99-100`). -/
def asymRecombine16 (sumHi : Int) (sumLo : Nat) : Int :=
  256 * sumHi + Int.ofNat sumLo

/-- 4-point Hadamard transform `(h0, h1, h2, h3)` of a 4-tuple `(a0, a1, a2, a3)` (`src/caracal/mesh.cpp:656-659`). -/
def hadamard4 (a0 a1 a2 a3 : Int) : Int × Int × Int × Int :=
  (a0 + a1 + a2 + a3,
   a0 - a1 + a2 - a3,
   a0 + a1 - a2 - a3,
   a0 - a1 - a2 + a3)

/-- L1 norm `|h0| + |h1| + |h2| + |h3|` of a 4-tuple (`Int.natAbs`). -/
def tuple4L1 (h : Int × Int × Int × Int) : Nat :=
  h.1.natAbs + h.2.1.natAbs + h.2.2.1.natAbs + h.2.2.2.natAbs

/-- Per-cell rank-1 Kronecker character maximum `c.ub[sneg] = max(|coef0|, |coef1|, |coef2|, |coef3|)`
    where `v_p = sum_k (-1)^(p & k) h_k` (`src/caracal/mesh.cpp:664-668`). -/
def cellWalshKronUb (h0 h1 h2 h3 : Int) : Nat :=
  let (coef0, coef1, coef2, coef3) := hadamard4 h0 h1 h2 h3
  max (max coef0.natAbs coef1.natAbs) (max coef2.natAbs coef3.natAbs)

/-- One rank-1 Kronecker character evaluation `s0 * (h0 + e2 * h1 + e1 * h2 + (e1 * e2) * h3)`
    contributed by a cell to FWHT output lane `u` (`src/caracal/mesh.cpp:708-711, 736-739`),
    where `s0, e1, e2 in {+1, -1}` are encoded as `Bool` (`false -> +1`, `true -> -1`). -/
def cellWalshKronEval (h0 h1 h2 h3 : Int) (neg0 neg1 neg2 : Bool) : Int :=
  let s0 : Int := if neg0 then -1 else 1
  let e1 : Int := if neg1 then -1 else 1
  let e2 : Int := if neg2 then -1 else 1
  s0 * (h0 + e2 * h1 + e1 * h2 + (e1 * e2) * h3)

/-- Inductive `m`-dimensional FWHT over binary trees of length `2^m`, modeling in-place radix-2/radix-4
    FWHT butterfly stages (`src/caracal/fwht_scalar.cpp:5-16`). -/
inductive Vec2Pow : Nat → Type where
  | leaf (v : Int) : Vec2Pow 0
  | node {m : Nat} (lo hi : Vec2Pow m) : Vec2Pow (m + 1)

def vec2PowAdd : {m : Nat} → Vec2Pow m → Vec2Pow m → Vec2Pow m
  | 0, .leaf a, .leaf b => .leaf (a + b)
  | _ + 1, .node a0 a1, .node b0 b1 => .node (vec2PowAdd a0 b0) (vec2PowAdd a1 b1)

def vec2PowSub : {m : Nat} → Vec2Pow m → Vec2Pow m → Vec2Pow m
  | 0, .leaf a, .leaf b => .leaf (a - b)
  | _ + 1, .node a0 a1, .node b0 b1 => .node (vec2PowSub a0 b0) (vec2PowSub a1 b1)

/-- Full `2^m`-point Fast Walsh-Hadamard Transform on `Vec2Pow m`. -/
def vec2PowFwht : {m : Nat} → Vec2Pow m → Vec2Pow m
  | 0, .leaf v => .leaf v
  | _ + 1, .node lo hi =>
      let fLo := vec2PowFwht lo
      let fHi := vec2PowFwht hi
      .node (vec2PowAdd fLo fHi) (vec2PowSub fLo fHi)

/-- Total L1 norm `\sum_u |t[u]|` of `Vec2Pow m`. -/
def vec2PowL1 : {m : Nat} → Vec2Pow m → Nat
  | 0, .leaf v => v.natAbs
  | _ + 1, .node lo hi => vec2PowL1 lo + vec2PowL1 hi

/-- Maximum absolute lane `max_u |t[u]|` (`L_infinity` norm) of `Vec2Pow m`. -/
def vec2PowMaxAbs : {m : Nat} → Vec2Pow m → Nat
  | 0, .leaf v => v.natAbs
  | _ + 1, .node lo hi => max (vec2PowMaxAbs lo) (vec2PowMaxAbs hi)

/-- All lanes of `Vec2Pow m` fit strictly inside signed 16-bit two's-complement `[-32768, +32767]`. -/
def vec2PowFitsInt16 : {m : Nat} → Vec2Pow m → Prop
  | 0, .leaf v => -32768 ≤ v ∧ v ≤ 32767
  | _ + 1, .node lo hi => vec2PowFitsInt16 lo ∧ vec2PowFitsInt16 hi

/-! ### 6. VTC `H0` Union-Bound False-Accept Model & `+1/+1` Bit `MIR|INV` Debit (`src/caracal/detect.cpp`, `src/caracal/mesh.cpp`) -/

/-- Active `(id, orientation, polarity)` hypothesis count under `ALLOW_MIRRORED` and `ALLOW_INVERTED`
    flags (`src/caracal/detect.cpp:588-589, 694`, `src/caracal/mesh.cpp:864-868`). -/
def vtcActiveHypotheses (baseHyps : Nat) (allowMir allowInv : Bool) : Nat :=
  baseHyps * (if allowMir then 2 else 1) * (if allowInv then 2 else 1)

/-- Integer/dyadic bit debit `baseBits + mirBit + invBit` (`+1` bit for `ALLOW_MIRRORED`,
    `+1` bit for `ALLOW_INVERTED`, `src/caracal/detect.cpp:694`, `src/caracal/mesh.cpp:866-868`). -/
def vtcPriorDebitBits (baseBits : Nat) (allowMir allowInv : Bool) : Nat :=
  baseBits + (if allowMir then 1 else 0) + (if allowInv then 1 else 0)

/-- Denominator-cleared VTC multi-hypothesis, multi-`beta`-look acceptance indicator:
    accepts outcome `ω` iff some active hypothesis `h < H_active` and scale look `ℓ < L`
    achieves likelihood-ratio numerator `lrNum h ℓ ω >= 2^(priorDebit + tauBits) * L * lrDen`. -/
def vtcAnyAccepts {H L Ω : Nat}
    (lrNum : Fin H → Fin L → Fin Ω → Nat)
    (debitBits tauBits lrDen : Nat) (ω : Fin Ω) : Bool :=
  (List.finRange H).any (fun h =>
    (List.finRange L).any (fun ℓ =>
      decide (2 ^ (debitBits + tauBits) * L * lrDen ≤ lrNum h ℓ ω)))

/-- Unnormalized `H0` false-accept probability mass of `vtcAnyAccepts` under discrete null weights `p0`. -/
def vtcFalseAcceptMass {H L Ω : Nat}
    (p0 : Fin Ω → Nat)
    (lrNum : Fin H → Fin L → Fin Ω → Nat)
    (debitBits tauBits lrDen : Nat) : Nat :=
  sumFinNat (fun ω => if vtcAnyAccepts lrNum debitBits tauBits lrDen ω then p0 ω else 0)

/-- Single-cell fair-sign likelihood-ratio numerator `2 * qAgr` on sign agreement, `2 * pDis` on
    sign disagreement, relative to denominator `pDis + qAgr`. -/
def fairSignCellLrNum (pDis qAgr : Nat) (obsSign tmplSign : Bool) : Nat :=
  if obsSign == tmplSign then 2 * qAgr else 2 * pDis

/-- `n`-cell product likelihood-ratio numerator across independent fair `H0` signs encoded by `mask : Nat`. -/
def fairSignWordLrNum : List (Nat × Nat × Bool) → Nat → Nat
  | [], _ => 1
  | (pDis, qAgr, tmpl) :: rest, mask =>
      fairSignCellLrNum pDis qAgr (mask % 2 == 1) tmpl * fairSignWordLrNum rest (mask / 2)

/-- `n`-cell product likelihood-ratio denominator `\prod_j (p_j + q_j)`. -/
def fairSignWordLrDen : List (Nat × Nat × Bool) → Nat
  | [] => 1
  | (pDis, qAgr, _) :: rest => (pDis + qAgr) * fairSignWordLrDen rest

/-! ### 7. Multi-Scale `M1`/`M3` 2D Prefix Filter & `rem_ub` Suffix Pruning (`src/caracal/nested/mesh.cpp`) -/

/-- A single observed local lattice cell read `(dx, dy, hardSync, syncScores, pipScores)` in `M1`/`M3`
    (`struct Read` in `src/caracal/nested/mesh.cpp:304-311`). -/
structure MsCellObs (q : Nat) where
  dx : Int
  dy : Int
  hardSync : Fin 8
  syncScore : Fin 8 → Int
  pipScore : Fin q → Int

/-- True 2D lattice bounds predicate `0 <= x + dx < n ∧ 0 <= y + dy < n`
    (`unsigned(x + r.x) < unsigned(n) && unsigned(y + r.y) < unsigned(n)`,
    `src/caracal/nested/mesh.cpp:428, 486, 586`). -/
def msInBounds2D (n : Nat) (x y dx dy : Int) : Bool :=
  decide (0 ≤ x + dx ∧ x + dx < Int.ofNat n ∧ 0 ≤ y + dy ∧ y + dy < Int.ofNat n)

/-- Flattened 1D offset `(x + n * y) + (dx + n * dy)` bounds check WITHOUT 2D row-wrap protection. -/
def msInBounds1D (n : Nat) (x y dx dy : Int) : Bool :=
  let idx := (x + Int.ofNat n * y) + (dx + Int.ofNat n * dy)
  decide (0 ≤ idx ∧ idx < Int.ofNat (n * n))

/-- Count of matching sync cells across a prefix list under strict 2D bounds (`prefixMatches2D`,
    `src/caracal/nested/mesh.cpp:424-432`). -/
def msPrefixMatches2D {q : Nat} (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (pref : List (MsCellObs q)) : Nat :=
  pref.foldl
    (fun acc r =>
      if msInBounds2D n x y r.dx r.dy then
        let idx := ((x + r.dx) + Int.ofNat n * (y + r.dy)).toNat
        acc + (if syncGrid idx == r.hardSync then 1 else 0)
      else acc)
    0

/-- Count of matching sync cells across a prefix list under unwrapped 1D flattened offsets. -/
def msPrefixMatches1D {q : Nat} (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (pref : List (MsCellObs q)) : Nat :=
  pref.foldl
    (fun acc r =>
      if msInBounds1D n x y r.dx r.dy then
        let idx := ((x + Int.ofNat n * y) + (r.dx + Int.ofNat n * r.dy)).toNat
        acc + (if syncGrid idx == r.hardSync then 1 else 0)
      else acc)
    0

/-- Per-cell maximum pip score `pmax_i = max_{l < q} r.p[l]` (`src/caracal/nested/mesh.cpp:415`)
    for `1 <= q`. -/
def msPipMax {q : Nat} (hq : 1 ≤ q) (pipScore : Fin q → Int) : Int :=
  (List.finRange q).foldl
    (fun acc l => max acc (pipScore l))
    (pipScore ⟨0, hq⟩)

/-- Per-cell sync contribution at registration `(x, y)` (`sv` in-bounds, `-10` out-of-bounds,
    `src/caracal/nested/mesh.cpp:486-488, 586-594`). -/
def msCellSyncContrib {q : Nat} (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (r : MsCellObs q) : Int :=
  if msInBounds2D n x y r.dx r.dy then
    let idx := ((x + r.dx) + Int.ofNat n * (y + r.dy)).toNat
    r.syncScore (syncGrid idx)
  else
    -10

/-- Per-cell raw upper-bound contribution `sv + pmax` in-bounds, `-10` out-of-bounds
    (`ub_raw` in `src/caracal/nested/mesh.cpp:586-594`). -/
def msCellUbRawContrib {q : Nat} (hq : 1 ≤ q) (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (r : MsCellObs q) : Int :=
  if msInBounds2D n x y r.dx r.dy then
    let idx := ((x + r.dx) + Int.ofNat n * (y + r.dy)).toNat
    r.syncScore (syncGrid idx) + msPipMax hq r.pipScore
  else
    -10

/-- Exact combined joint sync + pip registration score `T(a, id) = q * R(a) + q * sum_{i in V(a)} p_i[pip_i(id)]`
    (`src/caracal/nested/mesh.cpp:411, 529`). -/
def msJointExactScore {q : Nat} (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (cells : List (MsCellObs q)) (pipChoice : Nat → Fin q) : Int :=
  let rec loop : List (MsCellObs q) → Nat → Int → Int
    | [], _, acc => acc
    | r :: rest, idx, acc =>
        let term :=
          if msInBounds2D n x y r.dx r.dy then
            let gIdx := ((x + r.dx) + Int.ofNat n * (y + r.dy)).toNat
            Int.ofNat q * (r.syncScore (syncGrid gIdx) + r.pipScore (pipChoice idx))
          else
            Int.ofNat q * (-10)
        loop rest (idx + 1) (acc + term)
  loop cells 0 0

/-- Full raw upper bound `ub_raw` summed over a list of cells (`src/caracal/nested/mesh.cpp:584-599`). -/
def msUbRawSum {q : Nat} (hq : 1 ≤ q) (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (cells : List (MsCellObs q)) : Int :=
  cells.foldl (fun acc r => acc + msCellUbRawContrib hq n syncGrid x y r) 0

/-- Suffix upper bound `rem_ub` summing `smax_i + pmax_i` over remaining cells
    (`rem_ub[i] = rem_ub[i + 1] + smax[i] + pmax[i]`, `src/caracal/nested/mesh.cpp:419-420`). -/
def msRemUbSuffix {q : Nat} (hq : 1 ≤ q) (smaxFn : MsCellObs q → Int) :
    List (MsCellObs q) → Int
  | [] => 0
  | r :: rest => smaxFn r + msPipMax hq r.pipScore + msRemUbSuffix hq smaxFn rest

/-- `b`-bit boolean-cube Walsh character `(-1)^{popcount(u & j)}` (`+1` or `-1`). -/
def walshSign (u j : Nat) : Int :=
  if (bitVecPopcount (BitVec.ofNat 16 (u &&& j)) % 2) == 1 then -1 else 1

/-- `q`-ary (`q = 2^b`) Walsh expansion coefficient `v_j = \sum_{l < q} (-1)^{popcount((l ^ bias) & j)} p[l]`
    (`src/caracal/nested/mesh.cpp:520-524`). -/
def msCellWalshCoeff {q : Nat} (bias : Fin q) (pipPermScore : Fin q → Int) (j : Fin q) : Int :=
  sumFinInt (fun l : Fin q => walshSign (l.val ^^^ bias.val) j.val * pipPermScore l)

/-! ### 8. Zhang Planar-Homography Image of the Absolute Conic (`IAC`) Calibration (`src/caracal/calibrate.cpp`) -/

/-- Exact 3D integer/fixed-point vector `(x, y, z)` for projective homography & rotation columns. -/
structure Vec3Int where
  x : Int
  y : Int
  z : Int
  deriving DecidableEq

/-- Scalar multiple `s * v` of a 3D integer vector. -/
def vec3Scale (s : Int) (v : Vec3Int) : Vec3Int :=
  { x := s * v.x, y := s * v.y, z := s * v.z }

/-- Euclidean dot product `u · v = u.x * v.x + u.y * v.y + u.z * v.z`. -/
def vec3Dot (u v : Vec3Int) : Int :=
  u.x * v.x + u.y * v.y + u.z * v.z

/-- Upper-triangular pinhole camera intrinsics matrix `K = [[fx, skew, cx], [0, fy, cy], [0, 0, d]]`
    with homogeneous scale denominator `d`. -/
structure PinholeKInt where
  fx : Int
  skew : Int
  cx : Int
  fy : Int
  cy : Int
  d : Int
  deriving DecidableEq

/-- Apply pinhole intrinsics matrix `K` to a 3D ray/rotation column `r`. -/
def applyKInt (K : PinholeKInt) (r : Vec3Int) : Vec3Int :=
  { x := K.fx * r.x + K.skew * r.y + K.cx * r.z
    y := K.fy * r.y + K.cy * r.z
    z := K.d * r.z }

/-- Exact denominator-cleared adjugate `adj(K) = det(K) * K^{-1}` (`det(K) = fx * fy * d`). -/
def applyKAdjInt (K : PinholeKInt) (h : Vec3Int) : Vec3Int :=
  { x := K.fy * K.d * h.x - K.skew * K.d * h.y + (K.skew * K.cy - K.cx * K.fy) * h.z
    y := K.fx * K.d * h.y - K.fx * K.cy * h.z
    z := K.fx * K.fy * h.z }

/-- Denominator-cleared Image of the Absolute Conic (`IAC`) symmetric bilinear form
    `h1^T B h2 = (adj(K) h1) · (adj(K) h2) = det(K)^2 * h1^T (K^{-T} K^{-1}) h2`. -/
def zhangIacBilin (K : PinholeKInt) (h1 h2 : Vec3Int) : Int :=
  vec3Dot (applyKAdjInt K h1) (applyKAdjInt K h2)


/-! ### Pillar G (`CARACAL_1.0` / `Caracal-SC2`): Scale-Continuous `50 m -> 3 cm` Fiducial Definitions -/

/-- Denominator-cleared far-field antipodal macro-cell contrast `2 * num - den` for interior white fill `num / den`. -/
def scFarContrast (num den : Int) : Int :=
  2 * num - den

/-- Squared far-field correlation numerator `(2 * num - den)^2`. -/
def scFarEnergyNum (num den : Int) : Int :=
  scFarContrast num den * scFarContrast num den

/-- `Z_3 x Z_3` asymmetric 3-cell L-triomino orientation & offset beacon (`mask = 0x00b`: `{(0,0), (1,0), (0,1)}`). -/
def sc2OriBit (x y : Nat) : Nat :=
  let u := x % 3
  let v := y % 3
  if (u == 0 && v == 0) || (u == 1 && v == 0) || (u == 0 && v == 1) then 1 else 0

/-- 9-bit consecutive window word `[bitFn(i), ..., bitFn(i + 8)]` packed LSB-first into `0..511`. -/
def sc2Word9 (bitFn : Nat → Nat) (i : Nat) : Nat :=
  (bitFn i &&& 1) +
  ((bitFn (i + 1) &&& 1) <<< 1) +
  ((bitFn (i + 2) &&& 1) <<< 2) +
  ((bitFn (i + 3) &&& 1) <<< 3) +
  ((bitFn (i + 4) &&& 1) <<< 4) +
  ((bitFn (i + 5) &&& 1) <<< 5) +
  ((bitFn (i + 6) &&& 1) <<< 6) +
  ((bitFn (i + 7) &&& 1) <<< 7) +
  ((bitFn (i + 8) &&& 1) <<< 8)

/-- Closed-form `GF(8)` (`Fin 8`, 3 bits/cell) `Caracal-SC2` surface micro-torus cell value at `(x, y)`. -/
def sc2CellGF8 (bitFn : Nat → Nat) (x y : Nat) : Fin 8 :=
  let b0 := sc2OriBit x y &&& 1
  let b1 := bitFn (x + 3 * (y % 3)) &&& 1
  let b2 := bitFn (y + 3 * (x % 3)) &&& 1
  ⟨(b0 + 2 * b1 + 4 * b2) % 8, by omega⟩

/-- A `3 x 3` observed micro-torus window over `GF(8)` (`Fin 8`). -/
abbrev Sc2Win3x3 := Fin 3 → Fin 3 → Fin 8

/-- Extract the unrotated `3 x 3` `GF(8)` micro-torus window anchored at `(x0, y0)`. -/
def sc2Crop3x3 (bitFn : Nat → Nat) (x0 y0 : Nat) : Sc2Win3x3 :=
  fun dx dy => sc2CellGF8 bitFn (x0 + dx.val) (y0 + dy.val)

/-- `90`-degree rotation `(dx, dy) |-> (2 - dy, dx)` of a `3 x 3` `GF(8)` window. -/
def sc2Rot90 (w : Sc2Win3x3) : Sc2Win3x3 :=
  fun dx dy => w ⟨2 - dy.val, by omega⟩ dx

/-- `C_4` cyclic rotation (`0, 90, 180, 270` deg) of a `3 x 3` `GF(8)` window. -/
def sc2Rot3x3 (r : Fin 4) (w : Sc2Win3x3) : Sc2Win3x3 :=
  match r.val with
  | 0 => w
  | 1 => sc2Rot90 w
  | 2 => sc2Rot90 (sc2Rot90 w)
  | _ => sc2Rot90 (sc2Rot90 (sc2Rot90 w))

/-- Inverse `C_4` rotation index `(4 - r) mod 4`. -/
def sc2RotInv (r : Fin 4) : Fin 4 :=
  ⟨(4 - r.val) % 4, by omega⟩

/-- Extract the 9-bit orientation/offset beacon mask (`bit 0` across `3 x 3`) from an observed window. -/
def sc2OriMask9 (w : Sc2Win3x3) : Nat :=
  ((w ⟨0, by decide⟩ ⟨0, by decide⟩).val &&& 1) +
  (((w ⟨1, by decide⟩ ⟨0, by decide⟩).val &&& 1) <<< 1) +
  (((w ⟨2, by decide⟩ ⟨0, by decide⟩).val &&& 1) <<< 2) +
  (((w ⟨0, by decide⟩ ⟨1, by decide⟩).val &&& 1) <<< 3) +
  (((w ⟨1, by decide⟩ ⟨1, by decide⟩).val &&& 1) <<< 4) +
  (((w ⟨2, by decide⟩ ⟨1, by decide⟩).val &&& 1) <<< 5) +
  (((w ⟨0, by decide⟩ ⟨2, by decide⟩).val &&& 1) <<< 6) +
  (((w ⟨1, by decide⟩ ⟨2, by decide⟩).val &&& 1) <<< 7) +
  (((w ⟨2, by decide⟩ ⟨2, by decide⟩).val &&& 1) <<< 8)

/-- Pure `bit 0` canonical `3 x 3` beacon window for translation offset `(ux, uy) in Z_3 x Z_3`. -/
def sc2BeaconWin (ux uy : Fin 3) : Sc2Win3x3 :=
  fun dx dy => ⟨sc2OriBit (ux.val + dx.val) (uy.val + dy.val) % 8, by omega⟩

/-- Single `x`-stream bit (`bit 1`) at step `k in 0..8` from unrotated window `w0` given `uy = y0 mod 3`. -/
def sc2BitXAt (w0 : Sc2Win3x3) (uy : Fin 3) (k : Nat) : Nat :=
  ((w0 ⟨k % 3, by omega⟩ ⟨(k / 3 + 3 - uy.val) % 3, by omega⟩).val >>> 1) &&& 1

/-- Assemble 9 consecutive `x`-stream bits (`bit 1`) from unrotated window `w0` given `uy = y0 mod 3`. -/
def sc2ExtractWordX (w0 : Sc2Win3x3) (uy : Fin 3) : Nat :=
  sc2BitXAt w0 uy 0 + (sc2BitXAt w0 uy 1 <<< 1) + (sc2BitXAt w0 uy 2 <<< 2) +
  (sc2BitXAt w0 uy 3 <<< 3) + (sc2BitXAt w0 uy 4 <<< 4) + (sc2BitXAt w0 uy 5 <<< 5) +
  (sc2BitXAt w0 uy 6 <<< 6) + (sc2BitXAt w0 uy 7 <<< 7) + (sc2BitXAt w0 uy 8 <<< 8)

/-- Single `y`-stream bit (`bit 2`) at step `k in 0..8` from unrotated window `w0` given `ux = x0 mod 3`. -/
def sc2BitYAt (w0 : Sc2Win3x3) (ux : Fin 3) (k : Nat) : Nat :=
  ((w0 ⟨(k / 3 + 3 - ux.val) % 3, by omega⟩ ⟨k % 3, by omega⟩).val >>> 2) &&& 1

/-- Assemble 9 consecutive `y`-stream bits (`bit 2`) from unrotated window `w0` given `ux = x0 mod 3`. -/
def sc2ExtractWordY (w0 : Sc2Win3x3) (ux : Fin 3) : Nat :=
  sc2BitYAt w0 ux 0 + (sc2BitYAt w0 ux 1 <<< 1) + (sc2BitYAt w0 ux 2 <<< 2) +
  (sc2BitYAt w0 ux 3 <<< 3) + (sc2BitYAt w0 ux 4 <<< 4) + (sc2BitYAt w0 ux 5 <<< 5) +
  (sc2BitYAt w0 ux 6 <<< 6) + (sc2BitYAt w0 ux 7 <<< 7) + (sc2BitYAt w0 ux 8 <<< 8)

/-- Complete `O(1)` closed-form `3 x 3` `GF(8)` decoder returning `some (x0, y0, r)`. -/
def sc2Decode3x3 (invFn : Nat → Nat) (oriDec : Nat → Option (Fin 3 × Fin 3 × Fin 4))
    (w : Sc2Win3x3) : Option (Nat × Nat × Fin 4) :=
  match oriDec (sc2OriMask9 w) with
  | none => none
  | some (ux, uy, r) =>
    let w0 := sc2Rot3x3 (sc2RotInv r) w
    let x0 := invFn (sc2ExtractWordX w0 uy)
    let y0 := invFn (sc2ExtractWordY w0 ux)
    some (x0, y0, r)

/-- Focal-plane annulus visibility predicate `loPx <= f * R_0 * (3/5)^j / zMm <= hiPx`. -/
def sc2RingInAnnulus (loPx hiPx zMm : Nat) (j : Fin 16) : Prop :=
  loPx * zMm * (5 ^ j.val) ≤ 1600000 * (3 ^ j.val) ∧
  1600000 * (3 ^ j.val) ≤ hiPx * zMm * (5 ^ j.val)

/-- Explicit dual-ring altitude selector covering `zMm in [6, 53333]`. -/
def sc2SelectRingPair (zMm : Nat) : Fin 16 × Fin 16 :=
  if 7112 ≤ zMm then (⟨0, by decide⟩, ⟨1, by decide⟩)
  else if 4267 ≤ zMm then (⟨1, by decide⟩, ⟨2, by decide⟩)
  else if 2560 ≤ zMm then (⟨2, by decide⟩, ⟨3, by decide⟩)
  else if 1536 ≤ zMm then (⟨3, by decide⟩, ⟨4, by decide⟩)
  else if 922 ≤ zMm then (⟨4, by decide⟩, ⟨5, by decide⟩)
  else if 553 ≤ zMm then (⟨5, by decide⟩, ⟨6, by decide⟩)
  else if 332 ≤ zMm then (⟨6, by decide⟩, ⟨7, by decide⟩)
  else if 200 ≤ zMm then (⟨7, by decide⟩, ⟨8, by decide⟩)
  else if 120 ≤ zMm then (⟨8, by decide⟩, ⟨9, by decide⟩)
  else if 72 ≤ zMm then (⟨9, by decide⟩, ⟨10, by decide⟩)
  else if 43 ≤ zMm then (⟨10, by decide⟩, ⟨11, by decide⟩)
  else if 26 ≤ zMm then (⟨11, by decide⟩, ⟨12, by decide⟩)
  else if 16 ≤ zMm then (⟨12, by decide⟩, ⟨13, by decide⟩)
  else if 10 ≤ zMm then (⟨13, by decide⟩, ⟨14, by decide⟩)
  else (⟨14, by decide⟩, ⟨15, by decide⟩)

/-- Shortest circular angular distance in millidegrees modulo `period`. -/
def sc2CyclicDistMdeg (period a b : Nat) : Nat :=
  let d := if a ≤ b then (b - a) % period else (a - b) % period
  if d ≤ period - d then d else period - d

/-- Golden-angle ring offset `(j * 137.508 deg) mod 36.000 deg` in millidegrees. -/
def sc2GoldenAngle10Mdeg (j : Fin 16) : Nat :=
  (j.val * 137508) % 36000


/-- Volume of a radius-`r` (`r in {0, 1, 2}`) Hamming ball in `[GF(q)]^9` (`n = 9` cells, alphabet size `q`). -/
def sc2HammingBallVol9 (q r : Nat) : Nat :=
  match r with
  | 0 => 1
  | 1 => 1 + 9 * (q - 1)
  | _ => 1 + 9 * (q - 1) + 36 * (q - 1) * (q - 1)

/-- Number of oriented torus keys `4 * nSide^2` on an `nSide x nSide` 4-rotation surface grid. -/
def sc2OrientedKeyCount (nSide : Nat) : Nat :=
  4 * nSide * nSide

/-- Total uniform `[GF(8)]^m` joint sample-space cardinality `8^m` across `m` distinct observed cells. -/
def sc2Gf8SpaceCard (distinctCells : Nat) : Nat :=
  8 ^ distinctCells

end CaracalBounds
