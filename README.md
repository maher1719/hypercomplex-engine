<p align="center">
  <img src="https://raw.githubusercontent.com/maher1719/hypercomplex-engine/refs/heads/main/asset/logo.jpeg" alt="Project Banner" width="100%">
</p>

# hypercomplex-engine


[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://www.apache.org/licenses/LICENSE-2.0)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![GitHub Repo](https://img.shields.io/badge/GitHub-maher1719%2Fhypercomplex--engine-black?logo=github)](https://github.com/maher1719/hypercomplex-engine)
[![PyPI version](https://img.shields.io/pypi/v/hypercomplex-engine.svg)](https://pypi.org/project/hypercomplex-engine/)
[![DOI](https://zenodo.org/badge/github/1374784451.svg)](https://doi.org/10.5281/zenodo.25581078)
[![Ask DeepWiki](https://deepwiki.com/badge.svg)](https://deepwiki.com/maher1719/hypercomplex-engine)
[![Architecture diagram](https://gitdiagram.com/diagram-badge.svg)](https://gitdiagram.com/maher1719/hypercomplex-engine?utm_source=readme&utm_medium=badge)
[![Downloads](https://static.pepy.tech/badge/hypercomplex-engine)](https://pepy.tech/project/hypercomplex-engine)


Fast, cross validated multiplication and table generation for Cayley–Dickson algebras multiplication up to **one million digit** two elements index tested for O(1)/O(n) and depend on RAM allocation up to 2^13 or more for table builder.


For more info please visit All benchamrks in [BENCHMARKS.md](https://github.com/maher1719/hypercomplex-engine/blob/main/BENCHMARKS.md) and Jupyter Notebook used in [examples/benchmark/benchmark.ipynb](https://github.com/maher1719/hypercomplex-engine/blob/main/examples/benchmark/benchmark.ipynb) (note speed time may vary depend on your hardware).

This library provides the computational substrate for high-dimensional hypercomplex algebra, featuring:

- **Full multiplication table generation** for standard, split, and dual algebras.
- **O(n) holographic** table-free recursive descent multiplication.
- **O(1) fast bitwise** closed-form multiplication.
- **Second O(1) multiplier for standard** based on ([earlier preprint](https://osf.io/preprints/osf/byqfw_v3) sign compression/decompression, (could be found here [here](https://github.com/maher1719/hypercomplex-engine/blob/main/examples/Verifications/verification_compression_decompression.ipynb)). It is specific to standard hypercomplex only.
- **Version 0.6** Added **vectorized numpy** for standard hypercomplex!
- Version 0.7 Added arbitrary-width engines that break the 64-bit SIMD ceiling:
  **BitPlaneStandard** (bit-sliced) and **GradedSparseStandard** (graded-sparse,
  memory-optimal via Wilmot graded notation). Both cross-validated against the
  proven O(1) evaluator at widths up to 10,000 bits.
- **Integer, graded, and LaTeX** notation formatting.
- **CSV export** for tables (matrix and long formats).
- A **simple facade API** for everyday use, and direct low-level classes for advanced physics/math engines.


---

## Scope and limitations 

If you build upon this package, please read fully [Go to Scope, Strengths, and Limitations](#scope-strengths-and-limitations) below for more information or check [Scope, Strengths, and Limitations file](https://github.com/maher1719/hypercomplex-engine/blob/main/README_scope_and_limitations.md#scope-strengths-and-limitations)


## 📄 Publications & Preprints

This library serves as the formal verification substrate and computational engine for the following mathematical preprints:

**1. The Sign Structure of Cayley–Dickson and Split Algebras By Blocks**
*Proves the OPMT (Observed Patterns in Multiplication Table) sign laws, block decomposition, and the O(1) closed-form sign evaluator implemented in the `fast` engine of this library.*
* 📊 **Figshare:** [10.6084/m9.figshare.33705022](https://doi.org/10.6084/m9.figshare.33705022)
* 📦 **Zenodo:** [10.5281/zenodo.22051873](https://doi.org/10.5281/zenodo.22051873)

---

## Supported algebras

| Kind | Description |
|---|---|
| `standard` | Ordinary Cayley–Dickson algebras: real, complex, quaternions, octonions, sedenions, ... |
| `split` | Split Cayley–Dickson algebras: standard parent plus one split doubling at the top |
| `dual` | Dual extension of a standard algebra, with ε² = 0 |
| `dual_split` | Dual extension of a split algebra, with ε² = 0 |

---

## Flowchart of the applied Construction

<p align="center">
  <img src="https://raw.githubusercontent.com/maher1719/hypercomplex-engine/refs/heads/main/asset/flowchart_github_version.jpeg" alt="Flowchart of the construction" width="100%">
</p>

<details>
<summary>📊 <b>Click to view the Construction Flowchart (Vector SVG)</b></summary>
<br>

```mermaid

flowchart TD
    Start([Input: Target N ≥ 0]) --> Init["A₀ Real Numbers (n = 0)"]
    Init --> CheckN0{"Target N = 0?"}

    CheckN0 -- Yes --> AddEps0{"Add ε?"}
    CheckN0 -- No --> AddL["Add new imaginary unit 'l'"]

    AddEps0 -- Yes --> DualReal["Dual Real Numbers ℝ[ε]"]
    AddEps0 -- No --> MergeTop(( ))
    DualReal --> MergeTop
    MergeTop --> EndTop([End])

    AddL --> IsSplit{"Is it split?"}
    IsSplit -- Yes --> SplitHyp["Split Hypercomplex Aₙ₊₁<br/>(Set IsSplit = True)"]
    IsSplit -- No --> OrdHyp["Ordinary Hypercomplex Aₙ₊₁"]

    SplitHyp --> MergeMid(( ))
    OrdHyp --> MergeMid

    MergeMid --> AddEps{"Add ε?"}
    AddEps -- Yes --> DualHyp["Dual Hypercomplex Numbers<br/>Aₙ₊₁[ε]"]
    AddEps -- No --> CheckEnd{"IsSplit, or Reached<br/>Target Dimension (n + 1 = N)?"}

    DualHyp --> MergeBot(( ))
    CheckEnd -- Yes --> MergeBot
    CheckEnd -- No --> IncLoop["Aₙ = Aₙ₊₁<br/>n = n + 1"]
    IncLoop --> AddL

    MergeBot --> EndBot([End])


```

</details>


## Installation

Clone the repository:

```bash
git clone https://github.com/maher1719/hypercomplex-engine.git
cd hypercomplex-engine
```
Install with pip:

```bash
pip install hypercomplex-engine
```

Install in editable mode:

```bash
pip install -e .
```

Run the tests:

```bash
pytest -v
```

---

# Basic Use

The simplest way to use the library is through the top-level facade API.

```python
from hypercomplex_engine import (
    build_table,
    multiply,
    format_element,
    print_table,
    export_csv,
)
```

---

## Build a table

```python
table = build_table("standard", 3)
```

This builds the octonion multiplication table.

Dimensions:

```text
n = 0 -> real numbers,       dimension 1
n = 1 -> complex numbers,    dimension 2
n = 2 -> quaternions,        dimension 4
n = 3 -> octonions,          dimension 8
n = 4 -> sedenions,          dimension 16
```

---

## Print a table

```python
print_table(table, title="Octonions", mode="integer")
```

Example output style:

```text
      e0  e1  e2  e3  e4  e5  e6  e7
e0 | +e0 +e1 +e2 +e3 +e4 +e5 +e6 +e7
e1 | +e1 -e0 +e3 -e2 +e5 -e4 -e7 +e6
...
```

You can also use graded notation:

```python
print_table(table, title="Octonions", mode="graded")
```

Example:

```text
       1  o1  o2  o3  o4  o5  o6  o7
1   | +1 +o1 +o2 +o3 +o4 +o5 +o6 +o7
o1  | +o1 -1 ...
...
```

---

## Export a table to CSV

Matrix-style CSV:

```python
export_csv(
    "octonions_graded.csv",
    table,
    mode="graded",
    csv_mode="matrix",
)
```

Long-format CSV for data analysis:

```python
export_csv(
    "octonions_long.csv",
    table,
    mode="integer",
    csv_mode="long",
)
```

The long format produces rows like:

```csv
i,j,sign,index
0,0,1,0
0,1,1,1
1,0,1,1
1,1,-1,0
...
```

---

## Multiply two basis elements

```python
result = multiply("standard", (1, 1), (1, 2))

print(result)
# (1, 3)
```

This means:

```text
e1 * e2 = +e3
```

Format the result:

```python
print(format_element(result, mode="integer"))
# +e3

print(format_element(result, mode="graded"))
# +o12

print(format_element(result, mode="latex"))
# +e_{3}
```

Note:

```text
integer mode uses the basis index:
    e3

graded mode uses the generator decomposition:
    index 3 = binary 011 = generators 1 and 2 = o12
```

---

## Split multiplication

```python
result = multiply("split", (1, 1), (1, 1), dim=1)

print(result)
# (1, 0)
```

In split-complex numbers:

```text
e1² = +e0
```

---

## Dual multiplication

```python
# eps*e0 represented as local tuple: (sign, local_index, eps_flag)
eps_e0 = (1, 0, 1)

result = multiply("dual", (1, 0), eps_e0, dim=1)

print(result)
# (1, 0, 1)

print(format_element(result, mode="integer"))
# +eps
```

Nilpotency:

```python
result = multiply("dual", eps_e0, eps_e0, dim=1)

print(result)
# (0, 0, 0)
```

This means:

```text
ε² = 0
```

---

# Intermediate Use

The facade API is enough for most users.

For more control, you can choose the computation engine and work directly with tables or multipliers.

---

## Engines

The `multiply` function supports two engines:

```python
multiply(kind, a, b, dim=None, engine="fast")
```

| Engine | Complexity | Description |
|---|---:|---|
| `"fast"` | O(1) | Bitwise closed-form sign evaluator |
| `"holographic"` | O(n) | Recursive block descent |

Example:

```python
from hypercomplex_engine import multiply

a = (1, 3)
b = (1, 5)

fast_result = multiply("standard", a, b, engine="fast")
holo_result = multiply("standard", a, b, engine="holographic")

assert fast_result == holo_result
```

---

## Algebra kinds

```python
multiply("standard", a, b)
multiply("split", a, b, dim=3)
multiply("dual", a, b, dim=3)
multiply("dual_split", a, b, dim=3)
```

For `standard`, `dim` is not needed.

For `split`, `dual` and `dual_split`, `dim` is required.

---

## Table builders directly

```python
from hypercomplex_engine import (
    StandardTableBuilder,
    SplitTableBuilder,
    DualTableBuilder,
)

standard_builder = StandardTableBuilder()
split_builder = SplitTableBuilder()
dual_builder = DualTableBuilder()

signs, indices = standard_builder.build(3)
signs, indices = split_builder.build(3)
signs, indices, eps = dual_builder.build(2, split=False)
```

Return conventions:

```text
standard:
    signs, indices

split:
    signs, indices

dual:
    signs, indices, eps
```

For dual tables:

- `signs[i, j]` is the sign.
- `indices[i, j]` is the local base index.
- `eps[i, j]` is the epsilon flag.

---

## Multipliers directly

```python
from hypercomplex_engine import (
    StandardHolographic,
    SplitHolographic,
    DualHolographic,
)

holo = StandardHolographic()
result = holo.multiply((1, 1), (1, 2))

print(result)
# (1, 3)
```

Split:

```python
split_holo = SplitHolographic()
result = split_holo.multiply((1, 2), (1, 2), dim=2)

print(result)
# (1, 0)
```

Dual:

```python
dual_holo = DualHolographic(split=False)

result = dual_holo.multiply((1, 0), (1, 2), dim=1)

print(result)
# (1, 0, 1)
```

---

## Fast O(1) multipliers directly

```python
from hypercomplex_engine import (
    FastStandard,
    FastSplit,
    FastDual,
)

fast = FastStandard()

result = fast.multiply((1, 1), (1, 2))

print(result)
# (1, 3)
```

Split:

```python
fast_split = FastSplit()

result = fast_split.multiply((1, 2), (1, 2), dim=2)

print(result)
# (1, 0)
```

Dual:

```python
fast_dual = FastDual(split=False)

result = fast_dual.multiply((1, 0), (1, 0, 1), dim=1)

print(result)
# (1, 0, 1)
```

---

### Arbitrary-width engines (breaking the 64-bit ceiling)

The scalar `fast` and `holographic` engines support arbitrary precision natively
(Python big integers), but the **vectorized** engine is capped at 64 bits because
SIMD lanes are fixed-width. Version 0.7 adds two arbitrary-width engines that
remove this ceiling:

| Engine | Cost | Memory | Best for |
| --- | --- | --- | --- |
| `BitPlaneStandard` | O(B) per pair, O(N·B/L) batch | O(N·B) | dense arbitrary-width batches |
| `GradedSparseStandard` | O(p) per pair, O(N·p) batch | O(N·p) | sparse arbitrary-width indices (p ≪ B) |

Here `B` is the bit-width and `p` is the number of set bits (popcount). For the
sparse indices typical of symbolic and zero-divisor workloads, `GradedSparse`
is memory-optimal because its cost scales with the information content `p`,
not the ambient width `B`.

**BitPlaneStandard** (bit-sliced):
```python
from hypercomplex_engine import BitPlaneStandard

bp = BitPlaneStandard()
# Indices wider than 64 bits — impossible for np.uint64, fine here
i_arr = [2**200 + 5, 2**300, 7]
j_arr = [3, 2**150, 2**100]
signs, indices = bp.multiply_indices(i_arr, j_arr)
# signs[k] in {-1, +1}, indices[k] = i_arr[k] ^ j_arr[k]
```

```python
from hypercomplex_engine import GradedSparseStandard

gs = GradedSparseStandard()
sign, idx = gs.multiply_indices(2**1000 + 3, 5)

# Graded (Wilmot) notation: generator levels, o_k = bit position k-1
print(gs.graded_to_notation(gs.int_to_graded(idx)))  # e.g. "o1,2,1001"
```




## Formatting modes

| Mode | Example |
|---|---|
| `"integer"` | `+e5` |
| `"graded"` | `+o13` |
| `"latex"` | `+e_{5}` |
| `"latex_integer"` | `+e_{5}` |
| `"latex_graded"` | `+o_{13}` |

Example:

```python
from hypercomplex_engine import format_element

element = (-1, 5)

print(format_element(element, mode="integer"))
# -e5

print(format_element(element, mode="graded"))
# -o13

print(format_element(element, mode="latex"))
# -e_{5}

print(format_element(element, mode="latex_integer"))
# -e_{5}

print(format_element(element, mode="latex_graded"))
# -o_{13}
```

---

# Advanced Use

This section is for contributors, benchmarking, physics engines, and symbolic pipelines.

---

## Direct low-level imports

If you prefer explicit imports:

```python
from hypercomplex_engine.core.table_builder import (
    StandardTableBuilder,
    SplitTableBuilder,
    DualTableBuilder,
)

from hypercomplex_engine.core.holographic import (
    StandardHolographic,
    SplitHolographic,
    DualHolographic,
)

from hypercomplex_engine.core.fast import (
    FastStandard,
    FastSplit,
    FastDual,
)

from hypercomplex_engine.printer import (
    CDFormat,
    CDTablePrinter,
)
```

---

## Cross-validating O(1) against the full table

```python
from hypercomplex_engine import StandardTableBuilder, FastStandard

builder = StandardTableBuilder()
fast = FastStandard()

n = 4
signs, indices = builder.build(n)

dim = 1 << n

for i in range(dim):
    for j in range(dim):
        fast_sign, fast_idx = fast.multiply_indices(i, j)

        assert int(signs[i, j]) == fast_sign
        assert int(indices[i, j]) == fast_idx
```

This proves that the O(1) evaluator agrees with the O(4^n) table builder.

---

## Cross-validating split O(1) against the split table

```python
from hypercomplex_engine import SplitTableBuilder, FastSplit

builder = SplitTableBuilder()
fast = FastSplit()

n = 4
signs, indices = builder.build(n)

dim = 1 << n

for i in range(dim):
    for j in range(dim):
        fast_sign, fast_idx = fast.multiply_indices(i, j, dim=n)

        assert int(signs[i, j]) == fast_sign
        assert int(indices[i, j]) == fast_idx
```

---

## Dual local and global indices

For dual multiplication, the total dimension is:

```text
2^(dim + 1)
```

The epsilon bit is bit `dim`.

Example for `dim=1`:

```text
lower half: 0, 1        base elements
upper half: 2, 3        epsilon elements
```

The dual multipliers accept both:

```python
# global index tuple
(1, 2)

# local tuple with epsilon flag
(1, 0, 1)
```

Both represent ε·e₀ when `dim=1`.

The output convention is:

```python
(sign, local_index, eps_flag)
```

This makes formatting easy:

```python
from hypercomplex_engine import format_element

result = (1, 0, 1)

print(format_element(result, mode="integer"))
# +eps

print(format_element(result, mode="latex"))
# +\epsilon
```

---

## Using the fast engine in a physics loop

For simulations, avoid building large tables. Use the fast engine directly.

```python
from hypercomplex_engine import FastStandard

fast = FastStandard()

def basis_product(i: int, j: int):
    sign, index = fast.multiply((1, i), (1, j))
    return sign, index

sign, index = basis_product(1, 2)

print(sign, index)
# 1 3
```

For octonionic or higher-dimensional simulations, this avoids O(4^n) memory.

---

## Table size warning

Full table generation grows as:

```text
entries = 4^n
```

where `n` is the dimension exponent.

| n | Dimension | Entries |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 2 | 4 |
| 2 | 4 | 16 |
| 3 | 8 | 64 |
| 4 | 16 | 256 |
| 5 | 32 | 1,024 |
| 6 | 64 | 4,096 |
| 8 | 256 | 65,536 |
| 10 | 1,024 | 1,048,576 |
| 12 | 4,096 | 16,777,216 |

For large dimensions, prefer:

```python
engine="fast"
```

or:

```python
engine="holographic"
```

---

# API Reference

## Top-level functions

### `build_table(kind, n)`

Builds a multiplication table.

```python
table = build_table("standard", 3)
```

Returns:

```text
standard:
    (signs, indices)

split:
    (signs, indices)

dual:
    (signs, indices, eps)

dual_split:
    (signs, indices, eps)
```

---

### `multiply(kind, a, b, dim=None, engine="fast")`

Multiplies two basis elements.

```python
result = multiply("standard", (1, 1), (1, 2))
```

Returns:

```text
standard:
    (sign, index)

split:
    (sign, index)

dual:
    (sign, local_index, eps_flag)

dual_split:
    (sign, local_index, eps_flag)
```

---

### `format_element(element, mode="integer")`

Formats a basis element tuple.

```python
format_element((1, 3), mode="integer")
# "+e3"

format_element((1, 3), mode="graded")
# "+o12"
```

---

### `print_table(table, title=None, limit=None, mode="integer")`

Prints a table.

```python
table = build_table("standard", 2)
print_table(table, mode="graded")
```

---

### `export_csv(path, table, mode="integer", csv_mode="matrix")`

Exports a table to CSV.

```python
table = build_table("standard", 3)

export_csv(
    "octonions.csv",
    table,
    mode="graded",
    csv_mode="matrix",
)
```

CSV modes:

| `csv_mode` | Output |
|---|---|
| `"matrix"` | Spreadsheet-style grid |
| `"long"` | One row per product |

---

## Algebra kinds

| Kind | Meaning |
|---|---|
| `"standard"` | Ordinary Cayley–Dickson |
| `"split"` | Split Cayley–Dickson |
| `"dual"` | Dual extension of standard algebra |
| `"dual_split"` | Dual extension of split algebra |

Aliases:

```text
standard: "std", "ordinary", "o"
split:    "s"
dual:     "d", "dual_standard"
dual_split: "split_dual", "ds"
```

---

## Engines

| Engine | Aliases | Complexity |
|---|---|---:|
| `"fast"` | `"o1"`, `"bitwise"`, `"constant"` | O(1) Word-RAM |
| `"holographic"` | `"on"`, `"descent"` | O(n) |

---

# Mathematical Background

## Basis product rule

For standard and split Cayley–Dickson algebras:

```text
e_i * e_j = sign(i, j) * e_{i XOR j}
```

The index is always:

```text
i XOR j
```

The sign is determined by the OPMT block laws.

---

## Standard doubling formula

```text
(a, b)(c, d) = (ac - d* b, da + b c*)
```

with conjugation:

```text
e0* = e0
ek* = -ek for k > 0
```

---

## Split doubling formula

```text
(a, b)(c, d) = (ac + d* b, da + b c*)
```

The only difference from the standard construction is the sign of the `d* b` term.

This causes Block d signs to invert relative to the standard algebra.

---

## Block decomposition

Each multiplication table splits into four blocks:

```text
[ a  b ]
[ c  d ]
```

where:

```text
Block a: e_i * e_j
Block b: e_i * (e_j ℓ)
Block c: (e_i ℓ) * e_j
Block d: (e_i ℓ) * (e_j ℓ)
```

For standard algebras:

```text
Block d interior sign = -σ_a
```

For split algebras:

```text
Block d interior sign = +σ_a
```

---

## Dual numbers

Dual algebras adjoin ε such that:

```text
ε² = 0
```

Multiplication rules:

```text
e_i * e_j       = parent product
e_i * (ε e_j)   = ε (e_i e_j)
(ε e_i) * e_j   = ε (e_i e_j)
(ε e_i) * (ε e_j) = 0
```

---

# Complexity

| Operation | Complexity | Memory |
|---|---:|---:|
| Full table generation | O(4^n) | O(4^n) |
| Holographic multiplication | O(n) | O(1) |
| Fast bitwise multiplication | O(1) Word-RAM | O(1) |

For arbitrary-precision integers, the fast evaluator uses O(n) bit operations, where:

```text
n = ceil(log2(max(i, j) + 1))
```

---

# Testing

Run all tests:

```bash
pytest -v
```

Run specific test files:

```bash
pytest tests/test_mega_mother.py -v
pytest tests/test_fast_mode.py -v
```

The test suite validates:

- Basis notation conversion.
- Input validation.
- Standard table generation.
- Split table generation.
- Dual table generation.
- Holographic O(n) multiplication.
- Fast O(1) multiplication.
- Cross-validation between tables and multipliers.
- Facade API behavior.
- CSV export.

---

# Repository Structure

```text
hypercomplex_engine
├── asset
│   ├── logo.jpeg
│   └── logo.svg
├── core
│   ├── basis_element.py
│   ├── basis_notation.py
│   ├── bitplane
│   │   ├── bitplane_standard.py
│   │   └── __init__.py
│   ├── fast
│   │   ├── bit_utils.py
│   │   ├── fast_dual.py
│   │   ├── fast_split.py
│   │   ├── fast_standard.py
│   │   └── __init__.py
│   ├── graded
│   │   ├── graded_sparse_standard.py
│   │   └── __init__.py
│   ├── holographic
│   │   ├── dual.py
│   │   ├── __init__.py
│   │   ├── split.py
│   │   └── standard.py
│   ├── __init__.py
│   ├── table_builder
│   │   ├── common.py
│   │   ├── dual.py
│   │   ├── __init__.py
│   │   ├── split.py
│   │   └── standard.py
│   ├── validation.py
│   └── vectorized
│       ├── __init__.py
│       └── vectorized_standard.py
├── facade.py
├── __init__.py
└── printer
    ├── cd_format.py
    ├── cd_table_printer.py
    └── __init__.py
```

## GitDiagram



[![Architecture diagram of maher1719/hypercomplex-engine](https://gitdiagram.com/maher1719/hypercomplex-engine/diagram.png)](https://gitdiagram.com/maher1719/hypercomplex-engine?utm_source=readme&utm_medium=picture)

```mermaid
%% Generated by https://gitdiagram.com/maher1719/hypercomplex-engine
flowchart TD

subgraph group_api["Public API"]
  node_facade["Facade API<br/>[facade.py]"]
  node_validation["Input Validation<br/>[validation.py]"]
end

subgraph group_tables["Table Construction"]
  node_table_standard["Standard Tables<br/>[standard.py]"]
  node_table_split["Split Tables<br/>[split.py]"]
  node_table_dual["Dual Tables<br/>[dual.py]"]
  node_table_common["Table Primitives<br/>[common.py]"]
end

subgraph group_multipliers["Multiplication Engines"]
  node_fast_standard["Fast Standard<br/>[fast_standard.py]"]
  node_fast_split["Fast Split<br/>[fast_split.py]"]
  node_fast_dual["Fast Dual<br/>[fast_dual.py]"]
  node_bit_utils["Bit Utilities<br/>[bit_utils.py]"]
  node_holo_standard["Holographic Standard<br/>[standard.py]"]
  node_holo_split["Holographic Split<br/>[split.py]"]
  node_holo_dual["Holographic Dual<br/>[dual.py]"]
  node_vectorized["Vectorized Standard"]
  node_bitplane["Bit-Plane Standard"]
  node_graded_sparse["Graded-Sparse Standard"]
end

subgraph group_representation["Notation and Output"]
  node_basis_notation["Basis Notation<br/>[basis_notation.py]"]
  node_formatter["Element Formatter<br/>[cd_format.py]"]
  node_table_printer["Table Printer"]
end

node_caller(("Library User"))

node_caller -->|"calls API"| node_facade
node_facade -->|"validates inputs"| node_validation
node_facade -->|"builds tables"| node_table_standard
node_facade -->|"builds tables"| node_table_split
node_facade -->|"builds tables"| node_table_dual
node_table_standard -->|"validates dimension"| node_validation
node_table_standard -->|"uses primitives"| node_table_common
node_table_split -->|"validates dimension"| node_validation
node_table_split -->|"uses primitives"| node_table_common
node_table_split -->|"builds parent"| node_table_standard
node_facade -->|"dispatches multiply"| node_fast_standard
node_facade -->|"dispatches multiply"| node_fast_split
node_facade -->|"dispatches multiply"| node_fast_dual
node_facade -->|"dispatches multiply"| node_holo_standard
node_facade -->|"dispatches multiply"| node_holo_split
node_facade -->|"dispatches multiply"| node_holo_dual
node_fast_standard -->|"validates tuples"| node_validation
node_fast_standard -->|"uses helpers"| node_bit_utils
node_fast_split -->|"validates inputs"| node_validation
node_fast_split -->|"delegates parent"| node_fast_standard
node_holo_standard -->|"validates tuples"| node_validation
node_holo_split -->|"validates inputs"| node_validation
node_holo_split -->|"delegates parent"| node_holo_standard
node_facade -->|"prints tables"| node_table_printer
node_facade -->|"formats elements"| node_formatter
node_facade -.->|"supports notation"| node_basis_notation
node_formatter -->|"formats basis"| node_basis_notation
node_table_printer -->|"formats cells"| node_formatter
node_caller -.->|"uses engine"| node_vectorized
node_caller -.->|"uses engine"| node_bitplane
node_caller -.->|"uses engine"| node_graded_sparse

click node_facade "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/facade.py"
click node_validation "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/validation.py"
click node_table_standard "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/table_builder/standard.py"
click node_table_split "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/table_builder/split.py"
click node_table_dual "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/table_builder/dual.py"
click node_table_common "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/table_builder/common.py"
click node_fast_standard "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/fast/fast_standard.py"
click node_fast_split "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/fast/fast_split.py"
click node_fast_dual "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/fast/fast_dual.py"
click node_bit_utils "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/fast/bit_utils.py"
click node_holo_standard "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/holographic/standard.py"
click node_holo_split "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/holographic/split.py"
click node_holo_dual "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/holographic/dual.py"
click node_vectorized "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/vectorized/vectorized_standard.py"
click node_bitplane "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/bitplane/bitplane_standard.py"
click node_graded_sparse "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/graded/graded_sparse_standard.py"
click node_basis_notation "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/core/basis_notation.py"
click node_formatter "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/printer/cd_format.py"
click node_table_printer "https://github.com/maher1719/hypercomplex-engine/blob/main/hypercomplex_engine/printer/cd_table_printer.py"

classDef toneNeutral fill:#f8fafc,stroke:#334155,stroke-width:1.5px,color:#0f172a
classDef toneBlue fill:#dbeafe,stroke:#2563eb,stroke-width:1.5px,color:#172554
classDef toneAmber fill:#fef3c7,stroke:#d97706,stroke-width:1.5px,color:#78350f
classDef toneMint fill:#dcfce7,stroke:#16a34a,stroke-width:1.5px,color:#14532d
classDef toneRose fill:#ffe4e6,stroke:#e11d48,stroke-width:1.5px,color:#881337
classDef toneIndigo fill:#e0e7ff,stroke:#4f46e5,stroke-width:1.5px,color:#312e81
classDef toneTeal fill:#ccfbf1,stroke:#0f766e,stroke-width:1.5px,color:#134e4a
class node_facade,node_validation,node_caller toneBlue
class node_table_standard,node_table_split,node_table_dual,node_table_common toneAmber
class node_fast_standard,node_fast_split,node_fast_dual,node_bit_utils,node_holo_standard,node_holo_split,node_holo_dual,node_vectorized,node_bitplane,node_graded_sparse toneMint
class node_basis_notation,node_formatter,node_table_printer toneRose
```

# Scope, strengths and limitations


## What this package is

It computes the product of two **signed basis elements** of a Cayley–Dickson algebra: `±e_i × ±e_j → ±e_k` (or zero in dual algebras). It is a low-level component, a sign and index calculator, not a number type. There are no coefficients, no sums, and no vectors.

## Advantages

- **One job, small surface.** About 2,000 lines, one dependency (NumPy), and multipliers that keep no per-call state.
- **Two interchangeable engines.**
  - `fast` is a closed-form bitwise evaluator. It does constant work per call for word-sized indices, and cost grows only with bit length for arbitrary-precision indices.
  - `holographic` is an O(n) recursive descent, useful as a cross-check.
- **Works where tables cannot.** Only the two indices are needed, so indices hundreds of bits long are fine. Full tables need 4^n entries.
- **Cross-validated.** The test suite checks the table builders, the `fast` engine and the `holographic` engine against each other.
- **Strict about types.** `bool`, `float`, `str` and `list` inputs are rejected. Results are plain Python `int`s.
- **Tested on Python 3.10–3.14** and with NumPy 1.22 and newer.

## Input rules (0.4.x behavior)

| Kind | Element form | `dim` | Index range |
|---|---|---|---|
| `standard` | `(sign, index)` | not used | any integer ≥ 0 (no upper bound, since there is no `dim` to check against) |
| `split` | `(sign, index)` | **required** | `0 ≤ index < 2**dim` |
| `dual`, `dual_split` | `(sign, global_index)` or `(sign, local_index, eps)` | **required** | global: `0 ≤ i < 2**(dim+1)`; local: `0 ≤ i < 2**dim` |

- Elements must be **tuples**. Integers only, and NumPy integers are accepted.
- `sign` should be `-1` or `+1`. Note: `multiply` currently also accepts `0` as a formal zero and returns zero. **Do not rely on this**; it may be removed.
- Dual elements have two spellings of the same thing. At `dim=3`, `(1, 9)` and `(1, 1, 1)` both mean `+ε·e1` (global index `8 + 1`).
- **Known looseness:** at `dim=3`, `(1, 9, 1)` and even `(1, 9, 0)` are also accepted and read as `+ε·e1`. The second one contradicts itself, so don't rely on it.
- The dual result is always `(sign, local_index, eps)`, and `ε·ε` gives `(0, 0, 0)`.

## What the package cannot detect (your responsibility)

Elements are plain tuples, so they do not remember which algebra produced them.

- Feeding a result from one `dim` into an algebra of a different `dim` is not detected if the index happens to be in range.
- Mixing `standard` and `split` elements is not detected. The same tuple means different things: `e2·e2` is `-1` in the standard algebra, `+1` in `split` with `dim=2`, and `-1` in `split` with `dim>=3`.
- For `standard`, nothing tells you an index is "too big for the octonions".

## Not supported

- **No chain multiplication and no expressions.** `multiply` is strictly binary. You can pass a result into the next call yourself, but you choose the bracketing. From `n=3` (octonions) upward multiplication is **not associative**, so `(ab)c` and `a(bc)` can differ in sign.
- **No coefficients, sums, vectors, arrays, or parsing** of expressions like `e1+e2+e12`. This is planned for a separate package built on top of this one.
- **No addition, conjugation, norm, inverse, or division.**
- **`split` means one split doubling on top of a standard parent.** Other sign patterns are not offered.
- **`dual` and `dual_split`** extend a standard or split parent with a central `ε`, where `ε² = 0`.

## Algebra facts to keep in mind

| n | Standard | Split |
|---|---|---|
| 1 | complex, commutative | split-complex, commutative, has zero divisors |
| 2 | quaternions, associative, **not commutative** | split-quaternions, associative, not commutative |
| 3 | octonions, alternative, **not associative** | split-octonions, alternative, not associative, has zero divisors |
| ≥ 4 | sedenions and beyond: **zero divisors**, no longer alternative | no longer alternative |

## Convention

Products follow the standard doubling `(a, b)(c, d) = (ac − d*b, da + bc*)` (split algebras flip the sign of the `d*b` term at the top level). Other conventions give isomorphic algebras with **different tables**, so comparing against another source may show sign differences after relabeling. For example, here `e1·e2 = e3` and `e1·e6 = −e7`.

## Direct low-level classes

`FastStandard`, `FastSplit`, `FastDual`, `StandardHolographic`, `SplitHolographic` and `DualHolographic` are exported, but they validate **differently** from each other and from `multiply`. For example, `FastSplit` accepts a zero element while the other three reject it. Their `multiply_indices` methods do only minimal checks. **Prefer `multiply`.** These classes are not a stable API and are expected to become internal.

## Tables and memory

Full tables have `4**n` entries. `build_table` refuses requests above a default memory budget (`max_bytes`, 256 MiB):

- `standard` and `split` are allowed up to `n = 13`.
- `dual` and `dual_split` are allowed up to `n = 12`, since they are one doubling larger.

Use `estimate_table_bytes(kind, n)` to check a size, and pass a larger `max_bytes` (or `None`) if you really mean it. In dual tables, `sign == 0` marks `ε·ε`.

## Stability and planned changes

- Pin your dependency, for example `hypercomplex-engine>=0.4.1,<0.5`.
- *Planned for 0.5.0, subject to change:* stricter inputs (no zero elements, one dual form), and low-level classes made internal. Breaking changes will be listed in the release notes.
- Do not treat the package as 1.0-stable until it has been used by futur a palnned package the vector-and-expression package.

---


---

## Summary of What's New (for your own tracking)

| Addition | Where |
| :--- | :--- |
| Version 0.7 announcement | Features list |
| Arbitrary-width engines section + examples | Intermediate Use |
| Expanded complexity table (BitPlane, GradedSparse) | Complexity |
| New directories (`bitplane/`, `graded/`) | Repository Structure |
| New test files | Testing |
| New imports | Advanced Use |

Once you paste these in, the README will reflect the **complete engine family**: table builder → holographic O(n) → fast O(1) → vectorized (≤64-bit) → **BitPlane + GradedSparse (arbitrary-width)**. That's the full arc of the paper, now mirrored in the package docs.


# Citation

If you use this engine in your research, physics simulations, or geometric deep learning models, please cite the underlying theoretical preprints:

```bibtex
@article{ben abdessalem2026,
author = "maher ben abdessalem",
title = "{An O(1) Bitwise Evaluator for Cayley--Dickson Sign Structure: Ordinary, Split, Dual, and Tensor Constructions}",
year = "2026",
month = "9",
url = "https://figshare.com/articles/preprint/A_Proven_Sign_Law_for_Cayley-Dickson_Algebras_Ordinary_and_Split_Constructions/33705022",
doi = "10.6084/m9.figshare.33705022.v8"
}

```


### Acknowledgments

The author gratefully acknowledges **Prof. Derek Abbott**, **Dr. James M. Chappell**, and PhD candidate **Greg P. Wilmot** from the University of Adelaide, Australia, for the opportunity of collaboration and a deeper study of hypercomplex numbers. Special thanks go to **Greg P. Wilmot** for his work on the structure of Cayley-Dickson algebras and for acknowledging the author's contribution to his paper, *"Structure of the Cayley-Dickson algebras"* ([arXiv:2505.11747](https://arxiv.org)).


---

## References

- Guangbin Ren and Xin Zhao, "The Explicit Twisted Group Algebra Structure of
  the Cayley–Dickson Algebra," *Advances in Applied Clifford Algebras* 33,
  Article 49 (2023). https://doi.org/10.1007/s00006-023-01296-6 ·
  arXiv:2205.07986.

# License

Apache 2.0 License.

See [`LICENSE`](LICENSE) for details.

Copyright (c) 2026 Maher Ben Abdessalem
