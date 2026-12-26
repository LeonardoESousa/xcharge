"""Select the optional compiled backend once per worker."""
import os

native = None
if os.environ.get("KMC_BACKEND", "auto") != "python":
    try:
        from kmc import _fast as native
    except ImportError:
        if os.environ.get("KMC_BACKEND") == "native":
            raise
