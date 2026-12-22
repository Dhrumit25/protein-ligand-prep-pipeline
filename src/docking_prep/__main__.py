"""Allow ``python -m docking_prep``."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
