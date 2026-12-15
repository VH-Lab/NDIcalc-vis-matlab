# Symmetry tests

Cross-language tests with [NDIcalc-vis-python](https://github.com/VH-Lab/NDIcalc-vis-python).
They follow NDI's symmetry framework (NDI-python,
`docs/developer_notes/symmetry_tests.md`; NDI-matlab,
`tests/+ndi/+symmetry/+makeArtifacts/INSTRUCTIONS.md`):

- `+makeArtifacts`: each test writes an artifact to
  `<tempdir>/NDI/symmetryTest/matlabArtifacts/<namespace>/<className>/<testName>/`
  and leaves it there.
- `+readArtifacts`: each test reads the artifact of `matlabArtifacts` and of
  `pythonArtifacts`. A missing artifact is an assumption failure (Incomplete),
  not a pass.
- Shared code of a case (the session both languages build, the tables they
  compare) is in a package beside them, e.g. `+cellmap`. **It has a twin in
  NDIcalc-vis-python (`tests/symmetry/cellmap/cases.py`); change the two
  together.**

Run them from MATLAB:

```matlab
runtests('vis.symmetry.makeArtifacts', 'IncludeSubpackages', true)
runtests('vis.symmetry.readArtifacts', 'IncludeSubpackages', true)
```

The regular test workflow of this repository runs them too: the MATLAB
artifact is made and read back, and the Python one is reported Incomplete,
because no Python ran. The full cycle (MATLAB makes, Python makes and reads
both, MATLAB reads both) is the symmetry workflow of NDIcalc-vis-python.
