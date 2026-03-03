class SequenzaError(Exception):
    """Base class for sequenza-utils redesign errors."""


class DependencyError(SequenzaError):
    """Missing required runtime dependency."""


class OutputConfigurationError(SequenzaError):
    """Invalid output configuration."""


class InputDataError(SequenzaError):
    """Invalid input content or incompatible input files."""


class ChromosomeNamingError(InputDataError):
    """Input chromosome naming convention is incompatible."""


class ChromosomeSelectionError(InputDataError):
    """Chromosome selection cannot be satisfied from inputs."""


class RegionSpecificationError(InputDataError):
    """Requested region/chromosome specification is invalid."""


class QualityFormatError(InputDataError):
    """Unsupported quality-score format."""


class GCWindowError(InputDataError):
    """GC-window preparation or lookup failed."""


class ExternalToolError(SequenzaError):
    """External command invocation failed."""


class TabixError(ExternalToolError):
    """tabix invocation failed."""
