"""Moved: the SOCRATES builder now lives under ``scripts.spectral``."""
import sys

print("use: python -m scripts.spectral build <recipe.toml>", file=sys.stderr)
sys.exit(2)
