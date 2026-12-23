"""Root conftest so tests import the package from src/ without installation."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "src"))
