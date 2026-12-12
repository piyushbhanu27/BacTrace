"""Exception types with informative messages for invalid inputs."""


class InputValidationError(ValueError):
    """Raised when an input file or table does not satisfy the documented schema."""


class ValidationFailed(Exception):
    """Raised when input validation finds errors and --skip-validation was not given (exit code 1)."""

    def __init__(self, result):
        self.result = result
        super().__init__("; ".join(result["errors"]))


class ConfigError(ValueError):
    """Raised when the configuration is invalid."""
