"""Inspect every archive member, including code emitted by templates."""
import re
import subprocess
import sys

archive = sys.argv[1]
def read(*args):
    return subprocess.check_output([*args, archive],text=True)

symbols = read("nm","-S","-C")
sizes = read("size")
print(sizes,end="")
assert not re.search(r"_GLOBAL__sub_I|__cxx_global_var_init|__cxa_guard|\bDictionary\b",symbols)
assert not re.search(r"\bU (?:malloc|calloc|realloc|aligned_alloc|operator new)",symbols)
for row in sizes.splitlines()[1:]:
    assert int(row.split()[2]) == 0, row
assert not re.search(r"\.init_array|\.ctors\b",read("objdump","-h"))
members = re.split(r"(?m)^([\w.]+\.o):\s+file format",read("objdump","-d","-C"))
assert len(members)>1
for member, asm in zip(members[1::2],members[2::2]):
    if "x86-64" in asm or "i386" in asm:
        assert not re.search(r"\bvpdp\w+",asm),member
        if "avx512" not in member:
            assert not re.search(r"%zmm|%k[0-7]|^\s*[0-9a-f]+:\s+62 ",asm,re.M),member
        if "avx" not in member:
            assert not re.search(r"%ymm|\s+v[a-z]+\s+%",asm),member
        elif "avx512" in member:
            assert re.search(r"vpaddw.*%zmm",asm) and re.search(r"vpsubw.*%zmm",asm)
        else:
            assert re.search(r"vpaddw.*%ymm",asm) and re.search(r"vpsubw.*%ymm",asm)
    elif "neon" in member:
        assert re.search(r"add\s+v\d+\.8h",asm) and re.search(r"sub\s+v\d+\.8h",asm)
        assert not re.search(r"\b[us]dot\b|\bz\d+\.",asm)
print("Verified constructor, allocation, BSS and ISA isolation checks")
