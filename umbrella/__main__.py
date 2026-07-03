"""Enable ``python -m umbrella ...``."""
import sys

from umbrella.cli import main

if __name__ == "__main__":
    sys.exit(main())
