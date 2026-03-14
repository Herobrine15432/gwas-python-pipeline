class GWASError(Exception):
    """Base exception for the project."""


class SessionError(GWASError):
    """Raised when a session cannot be created, loaded, or updated."""


class InputValidationError(GWASError):
    """Raised when staged input files are malformed or inconsistent."""


class PlinkExecutionError(GWASError):
    """Raised when a PLINK command exits with a non-zero status."""
