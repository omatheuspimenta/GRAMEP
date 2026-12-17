"""Message class.

This class contains the messages used in the gramep package.
"""

import logging

from rich.console import Console
from rich.logging import RichHandler

# Define RESULT as a logging level
RESULT = 25
logging.addLevelName(RESULT, 'RESULT')


def result_logging(self, message, *args, **kws):
    """Define logging level."""
    self.log(RESULT, message, *args, **kws)


# Logging configuration
FORMAT = '%(message)s'
# format="[%(levelname)s]: "
logging.basicConfig(
    format=FORMAT,
    level='INFO',
    handlers=[
        RichHandler(
            console=Console(stderr=True),
            show_time=False,
            show_path=False,
            markup=True,
        )
    ],
)

logging.Logger.result = result_logging
log_text = logging.getLogger('rich')
log_text.setLevel(20)


class Messages:
    """Related about messages."""

    def __init__(self):
        """Initialize the class."""
        pass

    def info_intersections_saved(self, string):
        """Messages.

        Intersections saved in folder
        """
        log_text.info(
            ':white_check_mark::file_folder: Intersections saved in %s folder',
            string,
        )

    def info_start_objetive(self, string):
        """Messages.

        Algorithm start
        """
        log_text.info(':checkered_flag: Starting %s', string)

    def info_founded_exclusive_kmers(self, string):
        """Messages.

        Founded exclusive kmers
        """
        log_text.info(':mag: Found %s exclusive kmers', string)

    def info_done(self):
        """Messages.

        Done
        """
        log_text.info('Done! :boom::tada::sparkles:')
