# Contributing

## Calling Python (RDKit) through PythonCall

CRNSynthesizer uses Python RDKit through [PythonCall.jl](https://juliapy.github.io/PythonCall.jl/stable/). Some of these calls run once per molecule the search generates (for example in `from_SMILES`), so follow these rules:

- **Never touch Python at module load or precompile time.** A global like `const Chem = pyimport("rdkit.Chem")` crashes when called ([PythonCall guide, Precompilation](https://juliapy.github.io/PythonCall.jl/stable/pythoncall/)).
- **Cache imports and functions with `@pyconst` inside the function that uses them:** `@pyconst(pyimport("rdkit.Chem"))`, or `@pyconst(pyimport("rdkit.Chem").MolToSmiles)` to cache the function itself. The expression runs once, on the first call. Don't call `pyimport` uncached in code that runs per molecule, and don't use `@pyconst` at module top level.
- **Cross the Julia/Python boundary as few times as possible.** Each call and each `pyconvert` has a fixed cost. Prefer one RDKit call that returns everything (for example `DataStructs.BitVectToBinaryText(fp)` for a whole fingerprint) over looping in Julia and calling Python per atom or per bit. When a loop is unavoidable, run it in Python: define the function once with `pyexec` and call it once per molecule.
- **Convert straight to the Julia type you need**, for example `pyconvert(Vector{UInt8}, pybytes)`. Don't convert to an intermediate Python object such as a `list` first. To read a large list or array without copying it, use the no-copy wrappers (`PyList`, `PyArray`).
- **Check for `None` explicitly**: `pyis(mol, pybuiltins.None)`. RDKit returns `None` for SMILES it can't parse.
- **Threads:** only the thread holding the GIL may call Python, and that is the main thread by default. To call Python from `Threads.@threads`, wrap the loop in `PythonCall.GIL.@unlock` and each Python call in `PythonCall.GIL.@lock`. Otherwise the threads deadlock or Python crashes ([PythonCall FAQ](https://juliapy.github.io/PythonCall.jl/stable/faq/)). Multithreading support in PythonCall is still marked experimental.

Python packages are declared in `CondaPkg.toml`. RDKit is pinned to an exact version there, because canonical SMILES, fingerprints and BRICS fragments can change between RDKit releases, and those change search results. Re-run the benchmarks when you bump it.
