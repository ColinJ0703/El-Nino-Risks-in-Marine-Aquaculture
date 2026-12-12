"""Run the analysis and export this figure."""
from pathlib import Path
import sys
figure_dir = Path(__file__).resolve().parent
root = next(path for path in figure_dir.parents if (path / "Main/Reproduction/prepare_reproduction.py").is_file())
sys.path.insert(0, str(root / "Main/Reproduction"))
from reproduce_figure import main
if __name__ == "__main__":
    main(figure_dir)
