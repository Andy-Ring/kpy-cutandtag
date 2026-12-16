"""Compare the production estimator with direct least squares on synthetic ranks."""
import numpy as np
import pandas as pd
from rank_model import partial_rank

rng = np.random.default_rng(912)
a = pd.DataFrame(rng.normal(size=(120, 4)), columns=['mark','rna','x','y']).rank()
blocks = np.repeat(np.arange(12), 10)
weights = rng.multinomial(12, np.ones(12)/12, size=50)
result = partial_rank(a, 'rna', 'mark', (blocks, weights))
X = np.column_stack([np.ones(len(a)), a[['x','y']]])
Y = a[['mark','rna']].to_numpy()
residual = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
expected = [np.corrcoef(residual.T)[0,1]]
for w in weights:
    expected.append(np.corrcoef(np.repeat(residual, w[blocks], axis=0).T)[0,1])
np.testing.assert_allclose(result, expected, atol=1e-12, rtol=0)
print('Synthetic estimate and all 50 block draws passed.')
