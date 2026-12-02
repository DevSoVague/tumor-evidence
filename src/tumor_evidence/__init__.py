"""Is the evidence enough? Shared code for the HER2 and tissue-of-origin projects.

Keep this module free of heavy imports: `accel.enable()` has to run before pandas or
scikit-learn are imported for the GPU modes to take effect.
"""

__version__ = "0.1.0"
