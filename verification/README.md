# Verification

From the repository root, run the checks with Python 3.11 or later.

```sh
python verification/check.py
```

The script uses the Python standard library and exact rational arithmetic.

| Check | What the script compares |
| --- | --- |
| Two-setting reconstruction | For 264 fixed-seed chains of lengths 2 through 12, recover every relative site energy and squared positive hopping from exact return derivatives. Compute the biased moments independently by direct tridiagonal matrix multiplication and by the rank-one series. |
| Homometric chains | Verify that the two centered six-line Bloom spectra have the same full difference multiset, give distinct Jacobi parameters, and separate at derivative order four after a unit bias. |
| Below the single-setting threshold | Use exact row-sum bounds to certify that each of 33 distinct chain pairs lies within the promised norm. Check their equal return derivatives through order $`2n`$ under the specified bias. Spectral reflection proves equality at all times. |
| At the single-setting threshold | For centered rational spectral measures with known norm, use the continued-fraction resolvent of the interior block to bracket the biased extremal eigenvalue and certify its boundary weight is greater than one half. Run both bias signs. |
| Short-window lower-bound pair | Check that flipping the final-site field affects the biased return trace first at derivative order $`2n`$, with the exact predicted coefficient. |

These checks exercise exact derivatives, inverse reconstruction and finite spectral examples. The arguments in the [reconstruction proof](../science/reconstruction.md) establish the arbitrary-chain result. The [finite-window analysis](../science/finite-window.md) treats probability samples from independent shots and gives the conditions for its statistical bounds.
