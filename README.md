# Disproof of the Nishimori–Griffiths Conjecture on Monotonicity of Principal Lee–Yang Zeros and a Universal Low-Temperature Min-Cut Spectral Law

Two six-vertex graphs disprove Nishimori and Griffiths's Conjecture 2; a minimum-cut formula gives the leading low-temperature correction to each principal Lee–Yang zero.

**Manuscript** [Read the paper (PDF)](paper/paper.pdf)  
**Status** Public preprint · **Version** v4 · 2026-12-08

## Problem and prior work

[Nishimori and Griffiths (1983)](https://doi.org/10.1063/1.525638) asked in Conjecture 2 whether every principal Lee–Yang zero decreases strictly as the uniform ferromagnetic coupling increases on a finite connected graph. [Hou, Jiang, and Newman (2023)](https://doi.org/10.1007/s10955-023-03066-x) proved this for complete graphs.

## Main result

1. Theorem 1 expresses the leading low-temperature correction to each principal zero in terms of the sizes of the two sides of minimum edge cuts.
2. Theorem 2 gives a dumbbell and a spider tree as six-vertex counterexamples, and certifies monotonicity for the smaller connected graphs.
3. Theorem 3 gives counterexamples in regular, bipartite regular, and vertex-transitive families.

**Scope** The results concern uniform ferromagnetic coupling on finite connected simple graphs. Failure of monotonicity for a higher principal zero does not imply failure for the first zero.

## Reproduce

From the repository root, run the standalone verifier with Python, SymPy, and NumPy. The archived [JSON certificate](artifacts/nishimori_griffiths_conj2_certificate.json) records Python 3.11.2, SymPy 1.13.3, and NumPy 2.1.3.

```bash
python3 -m pip install -r code/requirements.txt
python3 code/verify_nishimori_griffiths_conj2.py
```

The script checks the small-graph enumeration, the two six-vertex examples, and bounds for the structured families. A successful run prints `ALL CHECKS PASSED (0 ERRORS)` and writes `nishimori_griffiths_conj2_certificate.json` in the working directory.

## Records and versions

- [Zenodo preprint v4, DOI: 10.5281/zenodo.24964678](https://doi.org/10.5281/zenodo.24964678) · Preferred paper record. The repository PDF matches the deposited file.

## Citation

See [CITATION.cff](CITATION.cff) for citation metadata.

## License

See [LICENSES.md](LICENSES.md) for the manuscript, verification code, and certificate licenses.
