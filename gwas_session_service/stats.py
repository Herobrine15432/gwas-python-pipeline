from __future__ import annotations

import numpy as np


"""
    Apply Benjamini-Hochberg False Discovery Rate (FDR) correction to p-values.
    
    The Benjamini-Hochberg procedure controls the False Discovery Rate (FDR),
    which is the expected proportion of false positives among all rejected hypotheses.
    This is less conservative than Bonferroni correction and more suitable for
    GWAS where thousands of tests are performed simultaneously.
    
    Algorithm:
    1. Sort p-values in ascending order
    2. For each p-value at rank i (1-indexed), compute adjusted p-value: p_i * n / i
    3. Enforce monotonicity by taking cumulative minimum from right to left
    4. Clip values to [0, 1] range
    5. Restore original order
    
    Args:
        p_values: Array of p-values to adjust. Can be any shape, will be flattened.
    
    Returns:
        Array of adjusted p-values (FDR q-values) in the same shape as input.
        Values represent the expected proportion of false positives if the
        corresponding threshold is used.
    
    Example:
            p_vals = np.array([0.001, 0.05, 0.03, 0.5])
            adjusted = benjamini_hochberg(p_vals)
            # adjusted will contain FDR-corrected q-values
    
    References:
        Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate:
        a practical and powerful approach to multiple testing. Journal of the Royal
        Statistical Society: Series B, 57(1), 289-300.
    """


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    

    p_values = np.asarray(p_values, dtype=float)
    

    n = len(p_values)
    

    order = np.argsort(p_values)
    

    ranked = p_values[order]
    

    adjusted = ranked * n / (np.arange(1, n + 1))
    

    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]

    adjusted = np.clip(adjusted, 0.0, 1.0)
    
    out = np.empty_like(adjusted)
    out[order] = adjusted
    
    return out
