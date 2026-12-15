"""Backward-compatible offline example; supports canonical and legacy CSVs."""
import sys
from dshi_lab.cli import main
if __name__ == '__main__':
    main(['analyze', *sys.argv[1:]])
