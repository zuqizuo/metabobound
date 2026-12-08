from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RUNTIME=ROOT/'.runtime' if (ROOT/'.runtime').exists() else ROOT.parents[1]/'work'
