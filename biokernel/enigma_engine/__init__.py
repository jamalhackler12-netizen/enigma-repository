"""Enigma Engine BioKernel: hybrid dataset, addressable space, ingestion.

`__version__` is declared here so a consumer can read it from the import rather
than parsing HANDOFF.json. The NDI session's `engine.importable` probe reported
version "?" against an empty __init__.py; an empty module is a reasonable thing
to find and a bad thing to have to guess from.

Nothing heavy is imported at module load: the submodules pull in numpy, and a
probe that only wants a version should not pay for that.
"""

__version__ = "1.3.0"
__all__ = ["__version__"]
