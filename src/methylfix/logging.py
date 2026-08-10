import sys
from pathlib import Path

from loguru import logger


def configure_logging(file: Path | None):
    """Custom logging."""
    logger.remove()
    logger.configure(
        patcher=lambda record: record["extra"].update(
            loc=f"{record['name']}:{record['function']}"
        )
    )
    logger.add(
        sys.stderr,
        format=(
            "<green>{time:YYYY-MM-DD HH:mm:ss.SSS}</green> | "
            "<level>{level: <8}</level> | "
            "<cyan>{extra[loc]: <48}</cyan> "
            "<level>{message}</level>"
        ),
    )
    if file is not None:
        logger.add(
            file,
            format=(
                "{time:YYYY-MM-DD HH:mm:ss.SSS} | "
                "{level: <8} | "
                "{extra[loc]: <45} - "
                "{message}"
            ),
        )
