"""Module execution entry point for `python -m lagottosv`."""

import sys

from lagottosv.cli import main

if __name__ == "__main__":
    sys.exit(main())
