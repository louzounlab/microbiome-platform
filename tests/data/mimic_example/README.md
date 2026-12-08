# miMic authors' example data (unchanged)

`for_process.csv` and `tag.csv` are copied byte for byte from
https://github.com/oshritshtossel/miMic/tree/master/example_data (LGPL-3.0):
257 samples × 263 ASVs of raw counts with a `taxonomy` row, and binary labels.

Used by `tests/test_reproduction.py`, which runs miMic exactly as the authors'
`example_use.py` does and checks that our engine gives identical results.

`tag_shuffled_phylum.csv` is **not real labels**. It is `tag.csv` with the `Tag` values permuted, made once with

```python
t = pd.read_csv("tag.csv", index_col=0)
t["Tag"] = np.random.default_rng(0).permutation(t["Tag"].to_numpy())
```

and committed as a file, so the test does not depend on numpy's generator staying the same between versions.
With these labels, miMic's first test passes at phylum level but its tree test finds nothing at kingdom or
phylum, which is the case `tests/test_mimic.py` checks for a clear message (instead of the authors' `IndexError`).
`tests/test_mimic.py` also checks that the file holds exactly the values of `tag.csv`, in a different order.
