"""Adapter for DHSVM: from the standard case to its input files."""

# whose input it writes
MADE_FOR = "https://github.com/pnnl/DHSVM-PNNL at e6f333d"


class DhsvmFileError(Exception):
    """A case cannot be written for DHSVM."""
