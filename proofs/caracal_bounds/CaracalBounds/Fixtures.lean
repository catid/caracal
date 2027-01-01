/-
  CaracalBounds/Fixtures.lean
  Pinned `CARACAL_1.0` codebook generator rows, Walsh quantization scales, and compact
  finite RREF / kernel certificates synchronized directly against `src/caracal/d4_codebook.hpp`,
  `src/caracal/fwht.hpp`, `src/caracal/mesh.cpp`, and `src/caracal/nested/mesh.cpp`.
-/

import CaracalBounds.Defs

namespace CaracalBounds

/-! ### 1. Pinned `CARACAL_1.0` Codebook & Quantization Constants -/

def kD4OrbitCount : Nat := 3664
def kD4StatesPerOrbit : Nat := 16
def kD4SignedStateCount : Nat := 58624
def kD4ParentCard : Nat := 65536
def kD4TranslateOverlapFloor : Nat := 51712
def kD4MaxSelfOrbitUpper : Nat := 10496

def kAsymD4Stride : Nat := 3712
def kAsymGroupAbsMax : Int := 512
def kAsymHiSumAbsMax : Int := 32
def kAsymLoSumMax : Nat := 4080
def kAsymTotalAbsMax : Int := 8192

def kGridCells : Nat := 64
def kGridWalshScale : Nat := 90
def kGridCellWalshL1Max : Nat := 362
def kGridTotalWalshL1Max : Nat := 23168

def kArray16Cells : Nat := 256
def kArray16WalshScale : Nat := 30
def kArray16CellWalshL1Max : Nat := 122
def kArray16TotalWalshL1Max : Nat := 31232

def kInt16Max : Int := 32767
def kInt16Min : Int := -32768

/-! ### 2. Pinned 16-Row `[64, 16]` `D4 × {±1}` Parent Generator `kD4Rows` (`src/caracal/d4_codebook.hpp:5-22`) -/

def kD4Rows : Fin 16 → BitVec 64
  | ⟨0, _⟩ => 0x2b55ccb24d33aad4#64
  | ⟨1, _⟩ => 0x7133556969553371#64
  | ⟨2, _⟩ => 0x81c3bdbd42423c7e#64
  | ⟨3, _⟩ => 0x7ebdbd3cc3424281#64
  | ⟨4, _⟩ => 0x99c3c3c3c3c3c399#64
  | ⟨5, _⟩ => 0x817e665a5a667e81#64
  | ⟨6, _⟩ => 0x914eed5dc43614b5#64
  | ⟨7, _⟩ => 0x39628c275973e339#64
  | ⟨8, _⟩ => 0x5bcd22f50aa3d598#64
  | ⟨9, _⟩ => 0x343139eecaa0ceb5#64
  | ⟨10, _⟩ => 0xb885f241c0f2fb47#64
  | ⟨11, _⟩ => 0x86402e1e3ab7bf07#64
  | ⟨12, _⟩ => 0x7095fd1ad631277f#64
  | ⟨13, _⟩ => 0x4e36faf8cbb79c82#64
  | ⟨14, _⟩ => 0x8d5c6797f143f956#64
  | _ => 0xffffffffffffffff#64

def kD4RotBasisU16 : Fin 16 → BitVec 16
  | ⟨0, _⟩ => 0x003d#16
  | ⟨1, _⟩ => 0x0024#16
  | ⟨2, _⟩ => 0x8022#16
  | ⟨3, _⟩ => 0x8032#16
  | ⟨4, _⟩ => 0x000c#16
  | ⟨5, _⟩ => 0x0020#16
  | ⟨6, _⟩ => 0x8f45#16
  | ⟨7, _⟩ => 0x8938#16
  | ⟨8, _⟩ => 0x8885#16
  | ⟨9, _⟩ => 0x8c80#16
  | ⟨10, _⟩ => 0x0314#16
  | ⟨11, _⟩ => 0x8830#16
  | ⟨12, _⟩ => 0x1038#16
  | ⟨13, _⟩ => 0x2035#16
  | ⟨14, _⟩ => 0xc001#16
  | _ => 0x8000#16

def kD4MirBasisU16 : Fin 16 → BitVec 16
  | ⟨0, _⟩ => 0x8001#16
  | ⟨1, _⟩ => 0x8002#16
  | ⟨2, _⟩ => 0x0004#16
  | ⟨3, _⟩ => 0x0008#16
  | ⟨4, _⟩ => 0x0010#16
  | ⟨5, _⟩ => 0x0020#16
  | ⟨6, _⟩ => 0x807c#16
  | ⟨7, _⟩ => 0x80a7#16
  | ⟨8, _⟩ => 0x0120#16
  | ⟨9, _⟩ => 0x0230#16
  | ⟨10, _⟩ => 0x8427#16
  | ⟨11, _⟩ => 0x8830#16
  | ⟨12, _⟩ => 0x9004#16
  | ⟨13, _⟩ => 0xa013#16
  | ⟨14, _⟩ => 0x403b#16
  | _ => 0x8000#16

def kD4FullRrefU : Fin 16 → BitVec 16
  | ⟨0, _⟩ => 0x9248#16
  | ⟨1, _⟩ => 0xb484#16
  | ⟨2, _⟩ => 0xa071#16
  | ⟨3, _⟩ => 0x9936#16
  | ⟨4, _⟩ => 0xaf28#16
  | ⟨5, _⟩ => 0x2a43#16
  | ⟨6, _⟩ => 0xbe8e#16
  | ⟨7, _⟩ => 0x2ad3#16
  | ⟨8, _⟩ => 0x8879#16
  | ⟨9, _⟩ => 0xb893#16
  | ⟨10, _⟩ => 0xc577#16
  | ⟨11, _⟩ => 0x9de9#16
  | ⟨12, _⟩ => 0xeebc#16
  | ⟨13, _⟩ => 0x7f8c#16
  | ⟨14, _⟩ => 0xc1f3#16
  | _ => 0xb60a#16

def kD4FullRrefPiv : Fin 16 → Nat
  | ⟨0, _⟩ => 0
  | ⟨1, _⟩ => 1
  | ⟨2, _⟩ => 2
  | ⟨3, _⟩ => 3
  | ⟨4, _⟩ => 4
  | ⟨5, _⟩ => 5
  | ⟨6, _⟩ => 6
  | ⟨7, _⟩ => 7
  | ⟨8, _⟩ => 8
  | ⟨9, _⟩ => 9
  | ⟨10, _⟩ => 10
  | ⟨11, _⟩ => 11
  | ⟨12, _⟩ => 12
  | ⟨13, _⟩ => 15
  | ⟨14, _⟩ => 16
  | _ => 18

def kD4Ker4x4Witness : Fin 25 → BitVec 16
  | ⟨0, _⟩ => 0x6eba#16
  | ⟨1, _⟩ => 0x2ad3#16
  | ⟨2, _⟩ => 0x0008#16
  | ⟨3, _⟩ => 0x2adb#16
  | ⟨4, _⟩ => 0xee92#16
  | ⟨5, _⟩ => 0x22d5#16
  | ⟨6, _⟩ => 0x0f38#16
  | ⟨7, _⟩ => 0x0010#16
  | ⟨8, _⟩ => 0x0f3f#16
  | ⟨9, _⟩ => 0x22ed#16
  | ⟨10, _⟩ => 0x0032#16
  | ⟨11, _⟩ => 0x000c#16
  | ⟨12, _⟩ => 0x000c#16
  | ⟨13, _⟩ => 0x000c#16
  | ⟨14, _⟩ => 0x22ed#16
  | ⟨15, _⟩ => 0x22e7#16
  | ⟨16, _⟩ => 0x4eeb#16
  | ⟨17, _⟩ => 0x0010#16
  | ⟨18, _⟩ => 0x4eec#16
  | ⟨19, _⟩ => 0xa2df#16
  | ⟨20, _⟩ => 0xeea8#16
  | ⟨21, _⟩ => 0x2acd#16
  | ⟨22, _⟩ => 0x2acd#16
  | ⟨23, _⟩ => 0xaac5#16
  | _ => 0xee80#16

def kD4Strip3x8Weight2Witness : Fin 6 → BitVec 16
  | ⟨0, _⟩ => 0x0a0a#16
  | ⟨1, _⟩ => 0x38a3#16
  | ⟨2, _⟩ => 0x0e9a#16
  | ⟨3, _⟩ => 0x0e9a#16
  | ⟨4, _⟩ => 0x66a4#16
  | ⟨5, _⟩ => 0x8a0a#16

def kD4Strip3x8RrefU : Fin 6 → Fin 16 → BitVec 16
  | ⟨0, _⟩, ⟨0, _⟩ => 0x9248#16
  | ⟨0, _⟩, ⟨1, _⟩ => 0xb484#16
  | ⟨0, _⟩, ⟨2, _⟩ => 0xa071#16
  | ⟨0, _⟩, ⟨3, _⟩ => 0x9936#16
  | ⟨0, _⟩, ⟨4, _⟩ => 0xaf28#16
  | ⟨0, _⟩, ⟨5, _⟩ => 0x2a43#16
  | ⟨0, _⟩, ⟨6, _⟩ => 0xbe8e#16
  | ⟨0, _⟩, ⟨7, _⟩ => 0x2ad3#16
  | ⟨0, _⟩, ⟨8, _⟩ => 0x8879#16
  | ⟨0, _⟩, ⟨9, _⟩ => 0xb893#16
  | ⟨0, _⟩, ⟨10, _⟩ => 0xc577#16
  | ⟨0, _⟩, ⟨11, _⟩ => 0x9de9#16
  | ⟨0, _⟩, ⟨12, _⟩ => 0xeebc#16
  | ⟨0, _⟩, ⟨13, _⟩ => 0x7f8c#16
  | ⟨0, _⟩, ⟨14, _⟩ => 0xc1f3#16
  | ⟨0, _⟩, _ => 0xb60a#16
  | ⟨1, _⟩, ⟨0, _⟩ => 0x2751#16
  | ⟨1, _⟩, ⟨1, _⟩ => 0x1872#16
  | ⟨1, _⟩, ⟨2, _⟩ => 0x60c5#16
  | ⟨1, _⟩, ⟨3, _⟩ => 0x03be#16
  | ⟨1, _⟩, ⟨4, _⟩ => 0x46f5#16
  | ⟨1, _⟩, ⟨5, _⟩ => 0x1723#16
  | ⟨1, _⟩, ⟨6, _⟩ => 0x2ad3#16
  | ⟨1, _⟩, ⟨7, _⟩ => 0x6682#16
  | ⟨1, _⟩, ⟨8, _⟩ => 0x41cb#16
  | ⟨1, _⟩, ⟨9, _⟩ => 0x38a3#16
  | ⟨1, _⟩, ⟨10, _⟩ => 0x0dd7#16
  | ⟨1, _⟩, ⟨11, _⟩ => 0xac6e#16
  | ⟨1, _⟩, ⟨12, _⟩ => 0x22eb#16
  | ⟨1, _⟩, ⟨13, _⟩ => 0x3f52#16
  | ⟨1, _⟩, ⟨14, _⟩ => 0x0a0a#16
  | ⟨1, _⟩, _ => 0x0ebd#16
  | ⟨2, _⟩, ⟨0, _⟩ => 0x2745#16
  | ⟨2, _⟩, ⟨1, _⟩ => 0x1a07#16
  | ⟨2, _⟩, ⟨2, _⟩ => 0x4a4f#16
  | ⟨2, _⟩, ⟨3, _⟩ => 0x96b8#16
  | ⟨2, _⟩, ⟨4, _⟩ => 0x6b43#16
  | ⟨2, _⟩, ⟨5, _⟩ => 0x3919#16
  | ⟨2, _⟩, ⟨6, _⟩ => 0x149d#16
  | ⟨2, _⟩, ⟨7, _⟩ => 0x50bb#16
  | ⟨2, _⟩, ⟨8, _⟩ => 0x0877#16
  | ⟨2, _⟩, ⟨9, _⟩ => 0x4f41#16
  | ⟨2, _⟩, ⟨10, _⟩ => 0x0a29#16
  | ⟨2, _⟩, ⟨11, _⟩ => 0x5b7e#16
  | ⟨2, _⟩, ⟨12, _⟩ => 0x5fea#16
  | ⟨2, _⟩, ⟨13, _⟩ => 0x49a4#16
  | ⟨2, _⟩, ⟨14, _⟩ => 0x41df#16
  | ⟨2, _⟩, _ => 0x3639#16
  | ⟨3, _⟩, ⟨0, _⟩ => 0x5c64#16
  | ⟨3, _⟩, ⟨1, _⟩ => 0x7203#16
  | ⟨3, _⟩, ⟨2, _⟩ => 0xefc7#16
  | ⟨3, _⟩, ⟨3, _⟩ => 0xe6f8#16
  | ⟨3, _⟩, ⟨4, _⟩ => 0x7427#16
  | ⟨3, _⟩, ⟨5, _⟩ => 0x292c#16
  | ⟨3, _⟩, ⟨6, _⟩ => 0x56f2#16
  | ⟨3, _⟩, ⟨7, _⟩ => 0x9d80#16
  | ⟨3, _⟩, ⟨8, _⟩ => 0xc1e8#16
  | ⟨3, _⟩, ⟨9, _⟩ => 0x1b4e#16
  | ⟨3, _⟩, ⟨10, _⟩ => 0xccc2#16
  | ⟨3, _⟩, ⟨11, _⟩ => 0x964b#16
  | ⟨3, _⟩, ⟨12, _⟩ => 0x3139#16
  | ⟨3, _⟩, ⟨13, _⟩ => 0x0e9a#16
  | ⟨3, _⟩, ⟨14, _⟩ => 0x3591#16
  | ⟨3, _⟩, _ => 0xbb3c#16
  | ⟨4, _⟩, ⟨0, _⟩ => 0xbe72#16
  | ⟨4, _⟩, ⟨1, _⟩ => 0xdbc5#16
  | ⟨4, _⟩, ⟨2, _⟩ => 0xe647#16
  | ⟨4, _⟩, ⟨3, _⟩ => 0x9594#16
  | ⟨4, _⟩, ⟨4, _⟩ => 0x50e4#16
  | ⟨4, _⟩, ⟨5, _⟩ => 0x2d8a#16
  | ⟨4, _⟩, ⟨6, _⟩ => 0x94bf#16
  | ⟨4, _⟩, ⟨7, _⟩ => 0xc9b4#16
  | ⟨4, _⟩, ⟨8, _⟩ => 0xd08a#16
  | ⟨4, _⟩, ⟨9, _⟩ => 0xb8b4#16
  | ⟨4, _⟩, ⟨10, _⟩ => 0x4554#16
  | ⟨4, _⟩, ⟨11, _⟩ => 0x0d12#16
  | ⟨4, _⟩, ⟨12, _⟩ => 0xb121#16
  | ⟨4, _⟩, ⟨13, _⟩ => 0xe6bc#16
  | ⟨4, _⟩, ⟨14, _⟩ => 0xb62e#16
  | ⟨4, _⟩, _ => 0x77ca#16
  | _, ⟨0, _⟩ => 0xa74c#16
  | _, ⟨1, _⟩ => 0x9cc4#16
  | _, ⟨2, _⟩ => 0x2d0c#16
  | _, ⟨3, _⟩ => 0x22e1#16
  | _, ⟨4, _⟩ => 0xa8d3#16
  | _, ⟨5, _⟩ => 0x1123#16
  | _, ⟨6, _⟩ => 0x2acd#16
  | _, ⟨7, _⟩ => 0x6cb6#16
  | _, ⟨8, _⟩ => 0x4be2#16
  | _, ⟨9, _⟩ => 0xb2b6#16
  | _, ⟨10, _⟩ => 0x2cad#16
  | _, ⟨11, _⟩ => 0xe515#16
  | _, ⟨12, _⟩ => 0x2065#16
  | _, ⟨13, _⟩ => 0x55da#16
  | _, ⟨14, _⟩ => 0x84b7#16
  | _, _ => 0x8a0a#16

def kD4Strip3x8RrefPiv : Fin 6 → Fin 16 → Nat
  | ⟨0, _⟩, ⟨0, _⟩ => 0
  | ⟨0, _⟩, ⟨1, _⟩ => 1
  | ⟨0, _⟩, ⟨2, _⟩ => 2
  | ⟨0, _⟩, ⟨3, _⟩ => 3
  | ⟨0, _⟩, ⟨4, _⟩ => 4
  | ⟨0, _⟩, ⟨5, _⟩ => 5
  | ⟨0, _⟩, ⟨6, _⟩ => 6
  | ⟨0, _⟩, ⟨7, _⟩ => 7
  | ⟨0, _⟩, ⟨8, _⟩ => 8
  | ⟨0, _⟩, ⟨9, _⟩ => 9
  | ⟨0, _⟩, ⟨10, _⟩ => 10
  | ⟨0, _⟩, ⟨11, _⟩ => 11
  | ⟨0, _⟩, ⟨12, _⟩ => 12
  | ⟨0, _⟩, ⟨13, _⟩ => 15
  | ⟨0, _⟩, ⟨14, _⟩ => 16
  | ⟨0, _⟩, _ => 18
  | ⟨1, _⟩, ⟨0, _⟩ => 8
  | ⟨1, _⟩, ⟨1, _⟩ => 9
  | ⟨1, _⟩, ⟨2, _⟩ => 10
  | ⟨1, _⟩, ⟨3, _⟩ => 11
  | ⟨1, _⟩, ⟨4, _⟩ => 12
  | ⟨1, _⟩, ⟨5, _⟩ => 13
  | ⟨1, _⟩, ⟨6, _⟩ => 14
  | ⟨1, _⟩, ⟨7, _⟩ => 15
  | ⟨1, _⟩, ⟨8, _⟩ => 16
  | ⟨1, _⟩, ⟨9, _⟩ => 17
  | ⟨1, _⟩, ⟨10, _⟩ => 18
  | ⟨1, _⟩, ⟨11, _⟩ => 19
  | ⟨1, _⟩, ⟨12, _⟩ => 20
  | ⟨1, _⟩, ⟨13, _⟩ => 21
  | ⟨1, _⟩, ⟨14, _⟩ => 25
  | ⟨1, _⟩, _ => 26
  | ⟨2, _⟩, ⟨0, _⟩ => 16
  | ⟨2, _⟩, ⟨1, _⟩ => 17
  | ⟨2, _⟩, ⟨2, _⟩ => 18
  | ⟨2, _⟩, ⟨3, _⟩ => 19
  | ⟨2, _⟩, ⟨4, _⟩ => 20
  | ⟨2, _⟩, ⟨5, _⟩ => 21
  | ⟨2, _⟩, ⟨6, _⟩ => 22
  | ⟨2, _⟩, ⟨7, _⟩ => 23
  | ⟨2, _⟩, ⟨8, _⟩ => 24
  | ⟨2, _⟩, ⟨9, _⟩ => 25
  | ⟨2, _⟩, ⟨10, _⟩ => 26
  | ⟨2, _⟩, ⟨11, _⟩ => 27
  | ⟨2, _⟩, ⟨12, _⟩ => 28
  | ⟨2, _⟩, ⟨13, _⟩ => 31
  | ⟨2, _⟩, ⟨14, _⟩ => 32
  | ⟨2, _⟩, _ => 33
  | ⟨3, _⟩, ⟨0, _⟩ => 24
  | ⟨3, _⟩, ⟨1, _⟩ => 25
  | ⟨3, _⟩, ⟨2, _⟩ => 26
  | ⟨3, _⟩, ⟨3, _⟩ => 27
  | ⟨3, _⟩, ⟨4, _⟩ => 28
  | ⟨3, _⟩, ⟨5, _⟩ => 29
  | ⟨3, _⟩, ⟨6, _⟩ => 30
  | ⟨3, _⟩, ⟨7, _⟩ => 31
  | ⟨3, _⟩, ⟨8, _⟩ => 32
  | ⟨3, _⟩, ⟨9, _⟩ => 33
  | ⟨3, _⟩, ⟨10, _⟩ => 34
  | ⟨3, _⟩, ⟨11, _⟩ => 36
  | ⟨3, _⟩, ⟨12, _⟩ => 40
  | ⟨3, _⟩, ⟨13, _⟩ => 41
  | ⟨3, _⟩, ⟨14, _⟩ => 42
  | ⟨3, _⟩, _ => 43
  | ⟨4, _⟩, ⟨0, _⟩ => 32
  | ⟨4, _⟩, ⟨1, _⟩ => 33
  | ⟨4, _⟩, ⟨2, _⟩ => 34
  | ⟨4, _⟩, ⟨3, _⟩ => 35
  | ⟨4, _⟩, ⟨4, _⟩ => 36
  | ⟨4, _⟩, ⟨5, _⟩ => 37
  | ⟨4, _⟩, ⟨6, _⟩ => 38
  | ⟨4, _⟩, ⟨7, _⟩ => 39
  | ⟨4, _⟩, ⟨8, _⟩ => 40
  | ⟨4, _⟩, ⟨9, _⟩ => 41
  | ⟨4, _⟩, ⟨10, _⟩ => 42
  | ⟨4, _⟩, ⟨11, _⟩ => 43
  | ⟨4, _⟩, ⟨12, _⟩ => 44
  | ⟨4, _⟩, ⟨13, _⟩ => 47
  | ⟨4, _⟩, ⟨14, _⟩ => 48
  | ⟨4, _⟩, _ => 50
  | _, ⟨0, _⟩ => 40
  | _, ⟨1, _⟩ => 41
  | _, ⟨2, _⟩ => 42
  | _, ⟨3, _⟩ => 43
  | _, ⟨4, _⟩ => 44
  | _, ⟨5, _⟩ => 45
  | _, ⟨6, _⟩ => 46
  | _, ⟨7, _⟩ => 47
  | _, ⟨8, _⟩ => 48
  | _, ⟨9, _⟩ => 49
  | _, ⟨10, _⟩ => 50
  | _, ⟨11, _⟩ => 51
  | _, ⟨12, _⟩ => 52
  | _, ⟨13, _⟩ => 53
  | _, ⟨14, _⟩ => 56
  | _, _ => 57

/-! ### 3. Rank & Kernel Decomposition Certificates for `(I + L_g)` on `E` (`g = 1..7`) -/

def kD4SelfFreeMask : Fin 8 → BitVec 16 := fun g =>
  match g.val with
  | 0 => 0xffff#16
  | 1 => 0xe830#16
  | 2 => 0xec3d#16
  | 3 => 0xe830#16
  | 4 => 0xec3e#16
  | 5 => 0xfd34#16
  | 6 => 0xec3e#16
  | _ => 0xfd34#16

def kD4SelfLeftInv : Fin 8 → Fin 16 → BitVec 16 := fun g b =>
  match g.val, b.val with
  | 0, 0 => 0x0000#16
  | 0, 1 => 0x0000#16
  | 0, 2 => 0x0000#16
  | 0, 3 => 0x0000#16
  | 0, 4 => 0x0000#16
  | 0, 5 => 0x0000#16
  | 0, 6 => 0x0000#16
  | 0, 7 => 0x0000#16
  | 0, 8 => 0x0000#16
  | 0, 9 => 0x0000#16
  | 0, 10 => 0x0000#16
  | 0, 11 => 0x0000#16
  | 0, 12 => 0x0000#16
  | 0, 13 => 0x0000#16
  | 0, 14 => 0x0000#16
  | 0, _ => 0x0000#16
  | 1, 0 => 0x0181#16
  | 1, 1 => 0x100e#16
  | 1, 2 => 0x1001#16
  | 1, 3 => 0x168c#16
  | 1, 4 => 0x0681#16
  | 1, 5 => 0x000d#16
  | 1, 6 => 0x0000#16
  | 1, 7 => 0x0140#16
  | 1, 8 => 0x1280#16
  | 1, 9 => 0x0000#16
  | 1, 10 => 0x0000#16
  | 1, 11 => 0x0346#16
  | 1, 12 => 0x0000#16
  | 1, 13 => 0x0000#16
  | 1, 14 => 0x0000#16
  | 1, _ => 0x0006#16
  | 2, 0 => 0x1240#16
  | 2, 1 => 0x1380#16
  | 2, 2 => 0x0000#16
  | 2, 3 => 0x02c2#16
  | 2, 4 => 0x00c0#16
  | 2, 5 => 0x0382#16
  | 2, 6 => 0x0000#16
  | 2, 7 => 0x0000#16
  | 2, 8 => 0x0000#16
  | 2, 9 => 0x0000#16
  | 2, 10 => 0x0000#16
  | 2, 11 => 0x0000#16
  | 2, 12 => 0x0000#16
  | 2, 13 => 0x0000#16
  | 2, 14 => 0x0000#16
  | 2, _ => 0x0002#16
  | 3, 0 => 0x0180#16
  | 3, 1 => 0x100c#16
  | 3, 2 => 0x1005#16
  | 3, 3 => 0x1684#16
  | 3, 4 => 0x068d#16
  | 3, 5 => 0x000d#16
  | 3, 6 => 0x0000#16
  | 3, 7 => 0x1240#16
  | 3, 8 => 0x0000#16
  | 3, 9 => 0x1580#16
  | 3, 10 => 0x0000#16
  | 3, 11 => 0x05cc#16
  | 3, 12 => 0x0000#16
  | 3, 13 => 0x0000#16
  | 3, 14 => 0x0000#16
  | 3, _ => 0x0006#16
  | 4, 0 => 0x0000#16
  | 4, 1 => 0x1180#16
  | 4, 2 => 0x1001#16
  | 4, 3 => 0x1240#16
  | 4, 4 => 0x0300#16
  | 4, 5 => 0x0100#16
  | 4, 6 => 0x0000#16
  | 4, 7 => 0x0000#16
  | 4, 8 => 0x0000#16
  | 4, 9 => 0x0000#16
  | 4, 10 => 0x0000#16
  | 4, 11 => 0x0000#16
  | 4, 12 => 0x0000#16
  | 4, 13 => 0x0000#16
  | 4, 14 => 0x0000#16
  | 4, _ => 0x0001#16
  | 5, 0 => 0x0000#16
  | 5, 1 => 0x0048#16
  | 5, 2 => 0x0041#16
  | 5, 3 => 0x0289#16
  | 5, 4 => 0x02c2#16
  | 5, 5 => 0x000b#16
  | 5, 6 => 0x0000#16
  | 5, 7 => 0x00c3#16
  | 5, 8 => 0x0000#16
  | 5, 9 => 0x0000#16
  | 5, 10 => 0x0000#16
  | 5, 11 => 0x0000#16
  | 5, 12 => 0x0000#16
  | 5, 13 => 0x0000#16
  | 5, 14 => 0x0000#16
  | 5, _ => 0x0000#16
  | 6, 0 => 0x0000#16
  | 6, 1 => 0x1281#16
  | 6, 2 => 0x12c0#16
  | 6, 3 => 0x1241#16
  | 6, 4 => 0x03c1#16
  | 6, 5 => 0x0280#16
  | 6, 6 => 0x0000#16
  | 6, 7 => 0x0000#16
  | 6, 8 => 0x0000#16
  | 6, 9 => 0x0000#16
  | 6, 10 => 0x0000#16
  | 6, 11 => 0x0000#16
  | 6, 12 => 0x0000#16
  | 6, 13 => 0x0000#16
  | 6, 14 => 0x0000#16
  | 6, _ => 0x0001#16
  | _, 0 => 0x0000#16
  | _, 1 => 0x0283#16
  | _, 2 => 0x028a#16
  | _, 3 => 0x0249#16
  | _, 4 => 0x00c9#16
  | _, 5 => 0x000b#16
  | _, 6 => 0x0000#16
  | _, 7 => 0x0000#16
  | _, 8 => 0x0000#16
  | _, 9 => 0x0000#16
  | _, 10 => 0x0000#16
  | _, 11 => 0x02c2#16
  | _, 12 => 0x0000#16
  | _, 13 => 0x0000#16
  | _, 14 => 0x0000#16
  | _, _ => 0x0000#16

def kD4SelfFreeLift : Fin 8 → Fin 16 → BitVec 16 := fun g b =>
  match g.val, b.val with
  | 0, 0 => 0x0001#16
  | 0, 1 => 0x0002#16
  | 0, 2 => 0x0004#16
  | 0, 3 => 0x0008#16
  | 0, 4 => 0x0010#16
  | 0, 5 => 0x0020#16
  | 0, 6 => 0x0040#16
  | 0, 7 => 0x0080#16
  | 0, 8 => 0x0100#16
  | 0, 9 => 0x0200#16
  | 0, 10 => 0x0400#16
  | 0, 11 => 0x0800#16
  | 0, 12 => 0x1000#16
  | 0, 13 => 0x2000#16
  | 0, 14 => 0x4000#16
  | 0, _ => 0x8000#16
  | 1, 0 => 0x0000#16
  | 1, 1 => 0x0000#16
  | 1, 2 => 0x0000#16
  | 1, 3 => 0x0000#16
  | 1, 4 => 0x001c#16
  | 1, 5 => 0x0020#16
  | 1, 6 => 0x0000#16
  | 1, 7 => 0x0000#16
  | 1, 8 => 0x0000#16
  | 1, 9 => 0x0000#16
  | 1, 10 => 0x0000#16
  | 1, 11 => 0x0e8a#16
  | 1, 12 => 0x0000#16
  | 1, 13 => 0x370c#16
  | 1, 14 => 0x4187#16
  | 1, _ => 0x8000#16
  | 2, 0 => 0x0001#16
  | 2, 1 => 0x0000#16
  | 2, 2 => 0x0006#16
  | 2, 3 => 0x000a#16
  | 2, 4 => 0x0010#16
  | 2, 5 => 0x0020#16
  | 2, 6 => 0x0000#16
  | 2, 7 => 0x0000#16
  | 2, 8 => 0x0000#16
  | 2, 9 => 0x0000#16
  | 2, 10 => 0x0482#16
  | 2, 11 => 0x0a02#16
  | 2, 12 => 0x0000#16
  | 2, 13 => 0x3382#16
  | 2, 14 => 0x4180#16
  | 2, _ => 0x8000#16
  | 3, 0 => 0x0000#16
  | 3, 1 => 0x0000#16
  | 3, 2 => 0x0000#16
  | 3, 3 => 0x0000#16
  | 3, 4 => 0x001c#16
  | 3, 5 => 0x0020#16
  | 3, 6 => 0x0000#16
  | 3, 7 => 0x0000#16
  | 3, 8 => 0x0000#16
  | 3, 9 => 0x0000#16
  | 3, 10 => 0x0000#16
  | 3, 11 => 0x0e8a#16
  | 3, 12 => 0x0000#16
  | 3, 13 => 0x370c#16
  | 3, 14 => 0x4187#16
  | 3, _ => 0x8000#16
  | 4, 0 => 0x0000#16
  | 4, 1 => 0x0003#16
  | 4, 2 => 0x0004#16
  | 4, 3 => 0x0008#16
  | 4, 4 => 0x0010#16
  | 4, 5 => 0x0020#16
  | 4, 6 => 0x0000#16
  | 4, 7 => 0x0000#16
  | 4, 8 => 0x0000#16
  | 4, 9 => 0x0000#16
  | 4, 10 => 0x0480#16
  | 4, 11 => 0x0a01#16
  | 4, 12 => 0x0000#16
  | 4, 13 => 0x3281#16
  | 4, 14 => 0x41c0#16
  | 4, _ => 0x8000#16
  | 5, 0 => 0x0000#16
  | 5, 1 => 0x0000#16
  | 5, 2 => 0x0006#16
  | 5, 3 => 0x0000#16
  | 5, 4 => 0x001a#16
  | 5, 5 => 0x0020#16
  | 5, 6 => 0x0000#16
  | 5, 7 => 0x0000#16
  | 5, 8 => 0x0189#16
  | 5, 9 => 0x0000#16
  | 5, 10 => 0x0680#16
  | 5, 11 => 0x080a#16
  | 5, 12 => 0x1003#16
  | 5, 13 => 0x200b#16
  | 5, 14 => 0x4009#16
  | 5, _ => 0x8000#16
  | 6, 0 => 0x0000#16
  | 6, 1 => 0x0002#16
  | 6, 2 => 0x0005#16
  | 6, 3 => 0x0009#16
  | 6, 4 => 0x0010#16
  | 6, 5 => 0x0020#16
  | 6, 6 => 0x0000#16
  | 6, 7 => 0x0000#16
  | 6, 8 => 0x0000#16
  | 6, 9 => 0x0000#16
  | 6, 10 => 0x0481#16
  | 6, 11 => 0x0a00#16
  | 6, 12 => 0x0000#16
  | 6, 13 => 0x3100#16
  | 6, 14 => 0x4041#16
  | 6, _ => 0x8000#16
  | _, 0 => 0x0000#16
  | _, 1 => 0x0000#16
  | _, 2 => 0x0006#16
  | _, 3 => 0x0000#16
  | _, 4 => 0x001a#16
  | _, 5 => 0x0020#16
  | _, 6 => 0x0000#16
  | _, 7 => 0x0000#16
  | _, 8 => 0x0188#16
  | _, 9 => 0x0000#16
  | _, 10 => 0x068a#16
  | _, 11 => 0x0800#16
  | _, 12 => 0x1001#16
  | _, 13 => 0x2002#16
  | _, 14 => 0x4008#16
  | _, _ => 0x8000#16


/-! ### `CARACAL_1.0` (`Caracal-SC2`) Pinned `548`-Byte Order-9 De Bruijn & `Z_3 x Z_3` L-Triomino Fixtures -/

/-- Pinned 8 x 64-bit `BitVec 64` chunks of the 512-bit Order-9 binary De Bruijn sequence (`x^9 + x^4 + 1` + `0^9`). -/
def kSc2Db9ChunkBv : Nat → BitVec 64
  | 0 => 0x3b2f61aa72188401#64
  | 1 => 0xcac9fb4937e5a851#64
  | 2 => 0x9ae345fd2c53180c#64
  | 3 => 0xbeb41bb6b05df1e6#64
  | 4 => 0x5e4b9c0ee9ea502a#64
  | 5 => 0x87b859b7a1cc2457#64
  | 6 => 0xc5b94826747de0ff#64
  | 7 => 0x1191d5b1c4a8d9f3#64
  | _ => 0#64

/-- O(1) bit extraction `D_9[idx mod 512] in {0, 1}` via `BitVec 64` shift. -/
def kSc2Db9Bit (idx : Nat) : Nat :=
  let i := idx % 512
  if ((kSc2Db9ChunkBv (i / 64) >>> (i % 64)) &&& 1#64) == 1#64 then 1 else 0

/-- O(log 512 = 9-step) balanced binary-tree inverse table mapping every 9-bit De Bruijn word `w in 0..511` to `0..511`. -/
def kSc2Db9Inv (w0 : Nat) : Nat :=
  let w := w0 % 512
  if w ≤ 255 then
    if w ≤ 127 then
      if w ≤ 63 then
        if w ≤ 31 then
          if w ≤ 15 then
            if w ≤ 7 then
              if w ≤ 3 then
                if w ≤ 1 then
                  if w ≤ 0 then
                    1
                  else
                    0
                else
                  if w ≤ 2 then
                    511
                  else
                    130
              else
                if w ≤ 5 then
                  if w ≤ 4 then
                    510
                  else
                    259
                else
                  if w ≤ 6 then
                    129
                  else
                    289
            else
              if w ≤ 11 then
                if w ≤ 9 then
                  if w ≤ 8 then
                    509
                  else
                    418
                else
                  if w ≤ 10 then
                    258
                  else
                    211
              else
                if w ≤ 13 then
                  if w ≤ 12 then
                    128
                  else
                    233
                else
                  if w ≤ 14 then
                    288
                  else
                    388
          else
            if w ≤ 23 then
              if w ≤ 19 then
                if w ≤ 17 then
                  if w ≤ 16 then
                    6
                  else
                    508
                else
                  if w ≤ 18 then
                    329
                  else
                    417
              else
                if w ≤ 21 then
                  if w ≤ 20 then
                    66
                  else
                    257
                else
                  if w ≤ 22 then
                    362
                  else
                    210
            else
              if w ≤ 27 then
                if w ≤ 25 then
                  if w ≤ 24 then
                    16
                  else
                    127
                else
                  if w ≤ 26 then
                    36
                  else
                    232
              else
                if w ≤ 29 then
                  if w ≤ 28 then
                    340
                  else
                    287
                else
                  if w ≤ 30 then
                    374
                  else
                    387
        else
          if w ≤ 47 then
            if w ≤ 39 then
              if w ≤ 35 then
                if w ≤ 33 then
                  if w ≤ 32 then
                    5
                  else
                    10
                else
                  if w ≤ 34 then
                    507
                  else
                    503
              else
                if w ≤ 37 then
                  if w ≤ 36 then
                    328
                  else
                    469
                else
                  if w ≤ 38 then
                    416
                  else
                    59
            else
              if w ≤ 43 then
                if w ≤ 41 then
                  if w ≤ 40 then
                    65
                  else
                    145
                else
                  if w ≤ 42 then
                    256
                  else
                    321
              else
                if w ≤ 45 then
                  if w ≤ 44 then
                    361
                  else
                    437
                else
                  if w ≤ 46 then
                    209
                  else
                    165
          else
            if w ≤ 55 then
              if w ≤ 51 then
                if w ≤ 49 then
                  if w ≤ 48 then
                    135
                  else
                    15
                else
                  if w ≤ 50 then
                    499
                  else
                    126
              else
                if w ≤ 53 then
                  if w ≤ 52 then
                    172
                  else
                    35
                else
                  if w ≤ 54 then
                    458
                  else
                    231
            else
              if w ≤ 59 then
                if w ≤ 57 then
                  if w ≤ 56 then
                    475
                  else
                    339
                else
                  if w ≤ 58 then
                    491
                  else
                    286
              else
                if w ≤ 61 then
                  if w ≤ 60 then
                    195
                  else
                    373
                else
                  if w ≤ 62 then
                    401
                  else
                    386
      else
        if w ≤ 95 then
          if w ≤ 79 then
            if w ≤ 71 then
              if w ≤ 67 then
                if w ≤ 65 then
                  if w ≤ 64 then
                    4
                  else
                    421
                else
                  if w ≤ 66 then
                    9
                  else
                    19
              else
                if w ≤ 69 then
                  if w ≤ 68 then
                    506
                  else
                    324
                else
                  if w ≤ 70 then
                    502
                  else
                    494
            else
              if w ≤ 75 then
                if w ≤ 73 then
                  if w ≤ 72 then
                    327
                  else
                    93
                else
                  if w ≤ 74 then
                    468
                  else
                    304
              else
                if w ≤ 77 then
                  if w ≤ 76 then
                    415
                  else
                    90
                else
                  if w ≤ 78 then
                    58
                  else
                    109
          else
            if w ≤ 87 then
              if w ≤ 83 then
                if w ≤ 81 then
                  if w ≤ 80 then
                    264
                  else
                    64
                else
                  if w ≤ 82 then
                    426
                  else
                    144
              else
                if w ≤ 85 then
                  if w ≤ 84 then
                    465
                  else
                    255
                else
                  if w ≤ 86 then
                    117
                  else
                    320
            else
              if w ≤ 91 then
                if w ≤ 89 then
                  if w ≤ 88 then
                    151
                  else
                    360
                else
                  if w ≤ 90 then
                    76
                  else
                    436
              else
                if w ≤ 93 then
                  if w ≤ 92 then
                    301
                  else
                    208
                else
                  if w ≤ 94 then
                    47
                  else
                    164
        else
          if w ≤ 111 then
            if w ≤ 103 then
              if w ≤ 99 then
                if w ≤ 97 then
                  if w ≤ 96 then
                    134
                  else
                    333
                else
                  if w ≤ 98 then
                    14
                  else
                    139
              else
                if w ≤ 101 then
                  if w ≤ 100 then
                    498
                  else
                    121
                else
                  if w ≤ 102 then
                    125
                  else
                    412
            else
              if w ≤ 107 then
                if w ≤ 105 then
                  if w ≤ 104 then
                    171
                  else
                    188
                else
                  if w ≤ 106 then
                    34
                  else
                    182
              else
                if w ≤ 109 then
                  if w ≤ 108 then
                    457
                  else
                    354
                else
                  if w ≤ 110 then
                    230
                  else
                    87
          else
            if w ≤ 119 then
              if w ≤ 115 then
                if w ≤ 113 then
                  if w ≤ 112 then
                    294
                  else
                    474
                else
                  if w ≤ 114 then
                    24
                  else
                    338
              else
                if w ≤ 117 then
                  if w ≤ 116 then
                    408
                  else
                    490
                else
                  if w ≤ 118 then
                    55
                  else
                    285
            else
              if w ≤ 123 then
                if w ≤ 121 then
                  if w ≤ 120 then
                    443
                  else
                    194
                else
                  if w ≤ 122 then
                    274
                  else
                    372
              else
                if w ≤ 125 then
                  if w ≤ 124 then
                    450
                  else
                    400
                else
                  if w ≤ 126 then
                    106
                  else
                    385
    else
      if w ≤ 191 then
        if w ≤ 159 then
          if w ≤ 143 then
            if w ≤ 135 then
              if w ≤ 131 then
                if w ≤ 129 then
                  if w ≤ 128 then
                    3
                  else
                    261
                else
                  if w ≤ 130 then
                    420
                  else
                    235
              else
                if w ≤ 133 then
                  if w ≤ 132 then
                    8
                  else
                    68
                else
                  if w ≤ 134 then
                    18
                  else
                    342
            else
              if w ≤ 139 then
                if w ≤ 137 then
                  if w ≤ 136 then
                    505
                  else
                    61
                else
                  if w ≤ 138 then
                    323
                  else
                    167
              else
                if w ≤ 141 then
                  if w ≤ 140 then
                    501
                  else
                    460
                else
                  if w ≤ 142 then
                    493
                  else
                    403
          else
            if w ≤ 151 then
              if w ≤ 147 then
                if w ≤ 145 then
                  if w ≤ 144 then
                    423
                  else
                    326
                else
                  if w ≤ 146 then
                    95
                  else
                    92
              else
                if w ≤ 149 then
                  if w ≤ 148 then
                    266
                  else
                    467
                else
                  if w ≤ 150 then
                    153
                  else
                    303
            else
              if w ≤ 155 then
                if w ≤ 153 then
                  if w ≤ 152 then
                    141
                  else
                    414
                else
                  if w ≤ 154 then
                    184
                  else
                    89
              else
                if w ≤ 157 then
                  if w ≤ 156 then
                    26
                  else
                    57
                else
                  if w ≤ 158 then
                    276
                  else
                    108
        else
          if w ≤ 175 then
            if w ≤ 167 then
              if w ≤ 163 then
                if w ≤ 161 then
                  if w ≤ 160 then
                    263
                  else
                    70
                else
                  if w ≤ 162 then
                    63
                  else
                    462
              else
                if w ≤ 165 then
                  if w ≤ 164 then
                    425
                  else
                    268
                else
                  if w ≤ 166 then
                    143
                  else
                    28
            else
              if w ≤ 171 then
                if w ≤ 169 then
                  if w ≤ 168 then
                    464
                  else
                    30
                else
                  if w ≤ 170 then
                    254
                  else
                    252
              else
                if w ≤ 173 then
                  if w ≤ 172 then
                    116
                  else
                    485
                else
                  if w ≤ 174 then
                    319
                  else
                    250
          else
            if w ≤ 183 then
              if w ≤ 179 then
                if w ≤ 177 then
                  if w ≤ 176 then
                    216
                  else
                    150
                else
                  if w ≤ 178 then
                    114
                  else
                    359
              else
                if w ≤ 181 then
                  if w ≤ 180 then
                    240
                  else
                    75
                else
                  if w ≤ 182 then
                    483
                  else
                    435
            else
              if w ≤ 187 then
                if w ≤ 185 then
                  if w ≤ 184 then
                    178
                  else
                    300
                else
                  if w ≤ 186 then
                    317
                  else
                    207
              else
                if w ≤ 189 then
                  if w ≤ 188 then
                    311
                  else
                    46
                else
                  if w ≤ 190 then
                    248
                  else
                    163
      else
        if w ≤ 223 then
          if w ≤ 207 then
            if w ≤ 199 then
              if w ≤ 195 then
                if w ≤ 193 then
                  if w ≤ 192 then
                    133
                  else
                    214
                else
                  if w ≤ 194 then
                    332
                  else
                    39
              else
                if w ≤ 197 then
                  if w ≤ 196 then
                    13
                  else
                    148
                else
                  if w ≤ 198 then
                    138
                  else
                    478
            else
              if w ≤ 203 then
                if w ≤ 201 then
                  if w ≤ 200 then
                    497
                  else
                    112
                else
                  if w ≤ 202 then
                    120
                  else
                    50
              else
                if w ≤ 205 then
                  if w ≤ 204 then
                    124
                  else
                    357
                else
                  if w ≤ 206 then
                    411
                  else
                    453
          else
            if w ≤ 215 then
              if w ≤ 211 then
                if w ≤ 209 then
                  if w ≤ 208 then
                    238
                  else
                    170
                else
                  if w ≤ 210 then
                    98
                  else
                    187
              else
                if w ≤ 213 then
                  if w ≤ 212 then
                    73
                  else
                    33
                else
                  if w ≤ 214 then
                    219
                  else
                    181
            else
              if w ≤ 219 then
                if w ≤ 217 then
                  if w ≤ 216 then
                    481
                  else
                    456
                else
                  if w ≤ 218 then
                    222
                  else
                    353
              else
                if w ≤ 221 then
                  if w ≤ 220 then
                    433
                  else
                    229
                else
                  if w ≤ 222 then
                    350
                  else
                    86
        else
          if w ≤ 239 then
            if w ≤ 231 then
              if w ≤ 227 then
                if w ≤ 225 then
                  if w ≤ 224 then
                    293
                  else
                    366
                else
                  if w ≤ 226 then
                    473
                  else
                    176
              else
                if w ≤ 229 then
                  if w ≤ 228 then
                    23
                  else
                    430
                else
                  if w ≤ 230 then
                    337
                  else
                    298
            else
              if w ≤ 235 then
                if w ≤ 233 then
                  if w ≤ 232 then
                    407
                  else
                    280
                else
                  if w ≤ 234 then
                    489
                  else
                    315
              else
                if w ≤ 237 then
                  if w ≤ 236 then
                    54
                  else
                    226
                else
                  if w ≤ 238 then
                    284
                  else
                    205
          else
            if w ≤ 247 then
              if w ≤ 243 then
                if w ≤ 241 then
                  if w ≤ 240 then
                    393
                  else
                    442
                else
                  if w ≤ 242 then
                    309
                  else
                    193
              else
                if w ≤ 245 then
                  if w ≤ 244 then
                    347
                  else
                    273
                else
                  if w ≤ 246 then
                    44
                  else
                    371
            else
              if w ≤ 251 then
                if w ≤ 249 then
                  if w ≤ 248 then
                    201
                  else
                    449
                else
                  if w ≤ 250 then
                    246
                  else
                    399
              else
                if w ≤ 253 then
                  if w ≤ 252 then
                    83
                  else
                    105
                else
                  if w ≤ 254 then
                    161
                  else
                    384
  else
    if w ≤ 383 then
      if w ≤ 319 then
        if w ≤ 287 then
          if w ≤ 271 then
            if w ≤ 263 then
              if w ≤ 259 then
                if w ≤ 257 then
                  if w ≤ 256 then
                    2
                  else
                    131
                else
                  if w ≤ 258 then
                    260
                  else
                    290
              else
                if w ≤ 261 then
                  if w ≤ 260 then
                    419
                  else
                    212
                else
                  if w ≤ 262 then
                    234
                  else
                    389
            else
              if w ≤ 267 then
                if w ≤ 265 then
                  if w ≤ 264 then
                    7
                  else
                    330
                else
                  if w ≤ 266 then
                    67
                  else
                    363
              else
                if w ≤ 269 then
                  if w ≤ 268 then
                    17
                  else
                    37
                else
                  if w ≤ 270 then
                    341
                  else
                    375
          else
            if w ≤ 279 then
              if w ≤ 275 then
                if w ≤ 273 then
                  if w ≤ 272 then
                    11
                  else
                    504
                else
                  if w ≤ 274 then
                    470
                  else
                    60
              else
                if w ≤ 277 then
                  if w ≤ 276 then
                    146
                  else
                    322
                else
                  if w ≤ 278 then
                    438
                  else
                    166
            else
              if w ≤ 283 then
                if w ≤ 281 then
                  if w ≤ 280 then
                    136
                  else
                    500
                else
                  if w ≤ 282 then
                    173
                  else
                    459
              else
                if w ≤ 285 then
                  if w ≤ 284 then
                    476
                  else
                    492
                else
                  if w ≤ 286 then
                    196
                  else
                    402
        else
          if w ≤ 303 then
            if w ≤ 295 then
              if w ≤ 291 then
                if w ≤ 289 then
                  if w ≤ 288 then
                    422
                  else
                    20
                else
                  if w ≤ 290 then
                    325
                  else
                    495
              else
                if w ≤ 293 then
                  if w ≤ 292 then
                    94
                  else
                    305
                else
                  if w ≤ 294 then
                    91
                  else
                    110
            else
              if w ≤ 299 then
                if w ≤ 297 then
                  if w ≤ 296 then
                    265
                  else
                    427
                else
                  if w ≤ 298 then
                    466
                  else
                    118
              else
                if w ≤ 301 then
                  if w ≤ 300 then
                    152
                  else
                    77
                else
                  if w ≤ 302 then
                    302
                  else
                    48
          else
            if w ≤ 311 then
              if w ≤ 307 then
                if w ≤ 305 then
                  if w ≤ 304 then
                    334
                  else
                    140
                else
                  if w ≤ 306 then
                    122
                  else
                    413
              else
                if w ≤ 309 then
                  if w ≤ 308 then
                    189
                  else
                    183
                else
                  if w ≤ 310 then
                    355
                  else
                    88
            else
              if w ≤ 315 then
                if w ≤ 313 then
                  if w ≤ 312 then
                    295
                  else
                    25
                else
                  if w ≤ 314 then
                    409
                  else
                    56
              else
                if w ≤ 317 then
                  if w ≤ 316 then
                    444
                  else
                    275
                else
                  if w ≤ 318 then
                    451
                  else
                    107
      else
        if w ≤ 351 then
          if w ≤ 335 then
            if w ≤ 327 then
              if w ≤ 323 then
                if w ≤ 321 then
                  if w ≤ 320 then
                    262
                  else
                    236
                else
                  if w ≤ 322 then
                    69
                  else
                    343
              else
                if w ≤ 325 then
                  if w ≤ 324 then
                    62
                  else
                    168
                else
                  if w ≤ 326 then
                    461
                  else
                    404
            else
              if w ≤ 331 then
                if w ≤ 329 then
                  if w ≤ 328 then
                    424
                  else
                    96
                else
                  if w ≤ 330 then
                    267
                  else
                    154
              else
                if w ≤ 333 then
                  if w ≤ 332 then
                    142
                  else
                    185
                else
                  if w ≤ 334 then
                    27
                  else
                    277
          else
            if w ≤ 343 then
              if w ≤ 339 then
                if w ≤ 337 then
                  if w ≤ 336 then
                    71
                  else
                    463
                else
                  if w ≤ 338 then
                    269
                  else
                    29
              else
                if w ≤ 341 then
                  if w ≤ 340 then
                    31
                  else
                    253
                else
                  if w ≤ 342 then
                    486
                  else
                    251
            else
              if w ≤ 347 then
                if w ≤ 345 then
                  if w ≤ 344 then
                    217
                  else
                    115
                else
                  if w ≤ 346 then
                    241
                  else
                    484
              else
                if w ≤ 349 then
                  if w ≤ 348 then
                    179
                  else
                    318
                else
                  if w ≤ 350 then
                    312
                  else
                    249
        else
          if w ≤ 367 then
            if w ≤ 359 then
              if w ≤ 355 then
                if w ≤ 353 then
                  if w ≤ 352 then
                    215
                  else
                    40
                else
                  if w ≤ 354 then
                    149
                  else
                    479
              else
                if w ≤ 357 then
                  if w ≤ 356 then
                    113
                  else
                    51
                else
                  if w ≤ 358 then
                    358
                  else
                    454
            else
              if w ≤ 363 then
                if w ≤ 361 then
                  if w ≤ 360 then
                    239
                  else
                    99
                else
                  if w ≤ 362 then
                    74
                  else
                    220
              else
                if w ≤ 365 then
                  if w ≤ 364 then
                    482
                  else
                    223
                else
                  if w ≤ 366 then
                    434
                  else
                    351
          else
            if w ≤ 375 then
              if w ≤ 371 then
                if w ≤ 369 then
                  if w ≤ 368 then
                    367
                  else
                    177
                else
                  if w ≤ 370 then
                    431
                  else
                    299
              else
                if w ≤ 373 then
                  if w ≤ 372 then
                    281
                  else
                    316
                else
                  if w ≤ 374 then
                    227
                  else
                    206
            else
              if w ≤ 379 then
                if w ≤ 377 then
                  if w ≤ 376 then
                    394
                  else
                    310
                else
                  if w ≤ 378 then
                    348
                  else
                    45
              else
                if w ≤ 381 then
                  if w ≤ 380 then
                    202
                  else
                    247
                else
                  if w ≤ 382 then
                    84
                  else
                    162
    else
      if w ≤ 447 then
        if w ≤ 415 then
          if w ≤ 399 then
            if w ≤ 391 then
              if w ≤ 387 then
                if w ≤ 385 then
                  if w ≤ 384 then
                    132
                  else
                    291
                else
                  if w ≤ 386 then
                    213
                  else
                    390
              else
                if w ≤ 389 then
                  if w ≤ 388 then
                    331
                  else
                    364
                else
                  if w ≤ 390 then
                    38
                  else
                    376
            else
              if w ≤ 395 then
                if w ≤ 393 then
                  if w ≤ 392 then
                    12
                  else
                    471
                else
                  if w ≤ 394 then
                    147
                  else
                    439
              else
                if w ≤ 397 then
                  if w ≤ 396 then
                    137
                  else
                    174
                else
                  if w ≤ 398 then
                    477
                  else
                    197
          else
            if w ≤ 407 then
              if w ≤ 403 then
                if w ≤ 401 then
                  if w ≤ 400 then
                    21
                  else
                    496
                else
                  if w ≤ 402 then
                    306
                  else
                    111
              else
                if w ≤ 405 then
                  if w ≤ 404 then
                    428
                  else
                    119
                else
                  if w ≤ 406 then
                    78
                  else
                    49
            else
              if w ≤ 411 then
                if w ≤ 409 then
                  if w ≤ 408 then
                    335
                  else
                    123
                else
                  if w ≤ 410 then
                    190
                  else
                    356
              else
                if w ≤ 413 then
                  if w ≤ 412 then
                    296
                  else
                    410
                else
                  if w ≤ 414 then
                    445
                  else
                    452
        else
          if w ≤ 431 then
            if w ≤ 423 then
              if w ≤ 419 then
                if w ≤ 417 then
                  if w ≤ 416 then
                    237
                  else
                    344
                else
                  if w ≤ 418 then
                    169
                  else
                    405
              else
                if w ≤ 421 then
                  if w ≤ 420 then
                    97
                  else
                    155
                else
                  if w ≤ 422 then
                    186
                  else
                    278
            else
              if w ≤ 427 then
                if w ≤ 425 then
                  if w ≤ 424 then
                    72
                  else
                    270
                else
                  if w ≤ 426 then
                    32
                  else
                    487
              else
                if w ≤ 429 then
                  if w ≤ 428 then
                    218
                  else
                    242
                else
                  if w ≤ 430 then
                    180
                  else
                    313
          else
            if w ≤ 439 then
              if w ≤ 435 then
                if w ≤ 433 then
                  if w ≤ 432 then
                    41
                  else
                    480
                else
                  if w ≤ 434 then
                    52
                  else
                    455
              else
                if w ≤ 437 then
                  if w ≤ 436 then
                    100
                  else
                    221
                else
                  if w ≤ 438 then
                    224
                  else
                    352
            else
              if w ≤ 443 then
                if w ≤ 441 then
                  if w ≤ 440 then
                    368
                  else
                    432
                else
                  if w ≤ 442 then
                    282
                  else
                    228
              else
                if w ≤ 445 then
                  if w ≤ 444 then
                    395
                  else
                    349
                else
                  if w ≤ 446 then
                    203
                  else
                    85
      else
        if w ≤ 479 then
          if w ≤ 463 then
            if w ≤ 455 then
              if w ≤ 451 then
                if w ≤ 449 then
                  if w ≤ 448 then
                    292
                  else
                    391
                else
                  if w ≤ 450 then
                    365
                  else
                    377
              else
                if w ≤ 453 then
                  if w ≤ 452 then
                    472
                  else
                    440
                else
                  if w ≤ 454 then
                    175
                  else
                    198
            else
              if w ≤ 459 then
                if w ≤ 457 then
                  if w ≤ 456 then
                    22
                  else
                    307
                else
                  if w ≤ 458 then
                    429
                  else
                    79
              else
                if w ≤ 461 then
                  if w ≤ 460 then
                    336
                  else
                    191
                else
                  if w ≤ 462 then
                    297
                  else
                    446
          else
            if w ≤ 471 then
              if w ≤ 467 then
                if w ≤ 465 then
                  if w ≤ 464 then
                    345
                  else
                    406
                else
                  if w ≤ 466 then
                    156
                  else
                    279
              else
                if w ≤ 469 then
                  if w ≤ 468 then
                    271
                  else
                    488
                else
                  if w ≤ 470 then
                    243
                  else
                    314
            else
              if w ≤ 475 then
                if w ≤ 473 then
                  if w ≤ 472 then
                    42
                  else
                    53
                else
                  if w ≤ 474 then
                    101
                  else
                    225
              else
                if w ≤ 477 then
                  if w ≤ 476 then
                    369
                  else
                    283
                else
                  if w ≤ 478 then
                    396
                  else
                    204
        else
          if w ≤ 495 then
            if w ≤ 487 then
              if w ≤ 483 then
                if w ≤ 481 then
                  if w ≤ 480 then
                    392
                  else
                    378
                else
                  if w ≤ 482 then
                    441
                  else
                    199
              else
                if w ≤ 485 then
                  if w ≤ 484 then
                    308
                  else
                    80
                else
                  if w ≤ 486 then
                    192
                  else
                    447
            else
              if w ≤ 491 then
                if w ≤ 489 then
                  if w ≤ 488 then
                    346
                  else
                    157
                else
                  if w ≤ 490 then
                    272
                  else
                    244
              else
                if w ≤ 493 then
                  if w ≤ 492 then
                    43
                  else
                    102
                else
                  if w ≤ 494 then
                    370
                  else
                    397
          else
            if w ≤ 503 then
              if w ≤ 499 then
                if w ≤ 497 then
                  if w ≤ 496 then
                    379
                  else
                    200
                else
                  if w ≤ 498 then
                    81
                  else
                    448
              else
                if w ≤ 501 then
                  if w ≤ 500 then
                    158
                  else
                    245
                else
                  if w ≤ 502 then
                    103
                  else
                    398
            else
              if w ≤ 507 then
                if w ≤ 505 then
                  if w ≤ 504 then
                    380
                  else
                    82
                else
                  if w ≤ 506 then
                    159
                  else
                    104
              else
                if w ≤ 509 then
                  if w ≤ 508 then
                    381
                  else
                    160
                else
                  if w ≤ 510 then
                    382
                  else
                    383

/-- O(log 36 = 6-step) balanced binary-tree `Z_3 x Z_3` L-triomino (`0x00b`) orientation & offset decoder. -/
def kSc2OriDecode (mask9 : Nat) : Option (Fin 3 × Fin 3 × Fin 4) :=
  if mask9 ≤ 134 then
    if mask9 ≤ 41 then
      if mask9 ≤ 22 then
        if mask9 ≤ 13 then
          if mask9 ≤ 11 then
            if mask9 == 11 then some (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨0, by decide⟩) else none
          else
            if mask9 == 13 then some (⟨0, by decide⟩, ⟨1, by decide⟩, ⟨3, by decide⟩) else none
        else
          if mask9 ≤ 19 then
            if mask9 == 19 then some (⟨0, by decide⟩, ⟨2, by decide⟩, ⟨3, by decide⟩) else none
          else
            if mask9 == 22 then some (⟨2, by decide⟩, ⟨0, by decide⟩, ⟨0, by decide⟩) else none
      else
        if mask9 ≤ 26 then
          if mask9 ≤ 25 then
            if mask9 == 25 then some (⟨2, by decide⟩, ⟨0, by decide⟩, ⟨1, by decide⟩) else none
          else
            if mask9 == 26 then some (⟨2, by decide⟩, ⟨2, by decide⟩, ⟨2, by decide⟩) else none
        else
          if mask9 ≤ 37 then
            if mask9 == 37 then some (⟨1, by decide⟩, ⟨0, by decide⟩, ⟨0, by decide⟩) else none
          else
            if mask9 ≤ 38 then
              if mask9 == 38 then some (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨3, by decide⟩) else none
            else
              if mask9 == 41 then some (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨2, by decide⟩) else none
    else
      if mask9 ≤ 67 then
        if mask9 ≤ 50 then
          if mask9 ≤ 44 then
            if mask9 == 44 then some (⟨2, by decide⟩, ⟨1, by decide⟩, ⟨1, by decide⟩) else none
          else
            if mask9 == 50 then some (⟨2, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩) else none
        else
          if mask9 ≤ 52 then
            if mask9 == 52 then some (⟨0, by decide⟩, ⟨2, by decide⟩, ⟨2, by decide⟩) else none
          else
            if mask9 == 67 then some (⟨1, by decide⟩, ⟨0, by decide⟩, ⟨1, by decide⟩) else none
      else
        if mask9 ≤ 88 then
          if mask9 ≤ 69 then
            if mask9 == 69 then some (⟨1, by decide⟩, ⟨1, by decide⟩, ⟨2, by decide⟩) else none
          else
            if mask9 == 88 then some (⟨0, by decide⟩, ⟨2, by decide⟩, ⟨0, by decide⟩) else none
        else
          if mask9 ≤ 104 then
            if mask9 == 104 then some (⟨2, by decide⟩, ⟨1, by decide⟩, ⟨3, by decide⟩) else none
          else
            if mask9 ≤ 131 then
              if mask9 == 131 then some (⟨2, by decide⟩, ⟨1, by decide⟩, ⟨2, by decide⟩) else none
            else
              if mask9 == 134 then some (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩) else none
  else
    if mask9 ≤ 296 then
      if mask9 ≤ 194 then
        if mask9 ≤ 176 then
          if mask9 ≤ 152 then
            if mask9 == 152 then some (⟨2, by decide⟩, ⟨2, by decide⟩, ⟨3, by decide⟩) else none
          else
            if mask9 == 176 then some (⟨2, by decide⟩, ⟨2, by decide⟩, ⟨0, by decide⟩) else none
        else
          if mask9 ≤ 193 then
            if mask9 == 193 then some (⟨0, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩) else none
          else
            if mask9 == 194 then some (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨3, by decide⟩) else none
      else
        if mask9 ≤ 208 then
          if mask9 ≤ 200 then
            if mask9 == 200 then some (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨1, by decide⟩) else none
          else
            if mask9 == 208 then some (⟨2, by decide⟩, ⟨0, by decide⟩, ⟨2, by decide⟩) else none
        else
          if mask9 ≤ 261 then
            if mask9 == 261 then some (⟨1, by decide⟩, ⟨1, by decide⟩, ⟨1, by decide⟩) else none
          else
            if mask9 ≤ 262 then
              if mask9 == 262 then some (⟨0, by decide⟩, ⟨1, by decide⟩, ⟨2, by decide⟩) else none
            else
              if mask9 == 296 then some (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨0, by decide⟩) else none
    else
      if mask9 ≤ 328 then
        if mask9 ≤ 321 then
          if mask9 ≤ 304 then
            if mask9 == 304 then some (⟨2, by decide⟩, ⟨0, by decide⟩, ⟨3, by decide⟩) else none
          else
            if mask9 == 321 then some (⟨1, by decide⟩, ⟨1, by decide⟩, ⟨3, by decide⟩) else none
        else
          if mask9 ≤ 324 then
            if mask9 == 324 then some (⟨1, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩) else none
          else
            if mask9 == 328 then some (⟨1, by decide⟩, ⟨0, by decide⟩, ⟨2, by decide⟩) else none
      else
        if mask9 ≤ 386 then
          if mask9 ≤ 352 then
            if mask9 == 352 then some (⟨0, by decide⟩, ⟨1, by decide⟩, ⟨1, by decide⟩) else none
          else
            if mask9 == 386 then some (⟨2, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩) else none
        else
          if mask9 ≤ 388 then
            if mask9 == 388 then some (⟨1, by decide⟩, ⟨0, by decide⟩, ⟨3, by decide⟩) else none
          else
            if mask9 ≤ 400 then
              if mask9 == 400 then some (⟨0, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩) else none
            else
              if mask9 == 416 then some (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨2, by decide⟩) else none

end CaracalBounds
