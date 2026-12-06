# Lets the experiment scripts be run directly (python3 experiments/xxx.py) from the project root.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
