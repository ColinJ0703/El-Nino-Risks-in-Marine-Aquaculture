"""Run the study analysis and export one figure from the registered inputs."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
SHARED = Path(__file__).resolve().parent
PLOTTING_TREE = Path("figure_sources/Main/Reproduction/Plotting")


def python(script, *arguments):
    subprocess.run([sys.executable, str(script), *map(str, arguments)], cwd=ROOT, check=True)


def prepare(work, upstream):
    if (work / "original/Reproduction/run.py").is_file():
        if not (work / PLOTTING_TREE / "apply_publication_style.py").is_file():
            raise ValueError("Prepare a fresh work directory with this edition of the package.")
        if upstream is not None:
            raise ValueError("Use a new work directory when adding upstream inputs.")
        python(SHARED / "prepare_reproduction.py", "--verify-only")
    else:
        arguments = ["--workdir", work]
        if upstream is not None:
            arguments.extend(["--local-inputs", upstream])
        python(SHARED / "prepare_reproduction.py", *arguments)


def analyze(work, figure, with_original_inputs):
    original = work / "original"
    addendum = work / "addendum"
    reference = work / "reference"
    core = original / "Reproduction"
    if not (work / "analysis_complete").is_file():
        python(core / "run.py", "analysis")
        (work / "analysis_complete").touch()
    model = reference / "Model_Input_Tables.zip"
    coverage = reference / "Supplementary_Data_2_full_csv_updated.zip"
    if figure in {"Extended_Data_Fig_4", "Fig_S16"}:
        out = work / "concentration"
        python(addendum / "concentration/audit_top_supply_vs_risk.py", model, coverage, out)
        python(addendum / "concentration/market_overlap.py", model, coverage, out)
    if figure in {"Extended_Data_Fig_5", "Extended_Data_Fig_6", "Fig_S22"}:
        name = "task2.py" if figure == "Extended_Data_Fig_5" else "task3.py"
        python(addendum / "Supplementary_Analyses_20261127/code" / name, "--project", addendum)
    if figure in {"Figure4", "Extended_Data_Fig_7", "Fig_S23", "Fig_S24", "Fig_S25"}:
        python(addendum / "global_adaptation/analyze_global_adaptation.py", original,
               coverage, work / "global_adaptation")
    if figure == "Fig_S01":
        python(addendum / "annual_exposure_window/fit_window_sensitivity.py",
               "--workflow", core / "workflow", "--output-dir", work / "annual_exposure_window")
    if figure == "Fig_S08":
        python(addendum / "Supplementary_Analyses_20261127/code/task1.py", "--project", addendum)
    if with_original_inputs and figure == "Fig_S21":
        python(core / "workflow/nearterm/code/check_climate.py")


def export(work, figure_dir, destination):
    figure = figure_dir.name
    plotting = work / PLOTTING_TREE
    with TemporaryDirectory(prefix="aquaculture-figure-") as tmp:
        rendering = Path(tmp)
        if figure.startswith("Fig_S"):
            part = figure_dir.parent.name
            node_env = os.environ.copy()
            node_paths = [str(ROOT / "node_modules")]
            if node_env.get("NODE_PATH"):
                node_paths.append(node_env["NODE_PATH"])
            node_env.update(NODE_PATH=os.pathsep.join(node_paths), SI_PYTHON=sys.executable)
            subprocess.run(["node", str(plotting / "render_current_si.cjs"), part,
                            str(rendering), "--native", figure[-2:]], cwd=ROOT, check=True,
                           env=node_env)
            source = rendering / part / f"Supplementary_Fig_{figure[-2:]}.pdf"
        else:
            python(plotting / "apply_publication_style.py", work / "figure_vectors", rendering)
            source = rendering / f"{figure}.pdf"
        if destination.resolve() == (figure_dir / "Figure.pdf").resolve():
            raise ValueError("Choose an output path outside the distributed figure.")
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
    print(f"Exported {destination}")


def main(figure_dir):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, help="new or previously prepared analysis directory")
    parser.add_argument("--output", type=Path, help="destination PDF, separate from the deposited PDF")
    parser.add_argument("--plot-only", action="store_true", help="render from the deposited figure inputs")
    parser.add_argument("--local-inputs", type=Path, help="optional provider input directory")
    args = parser.parse_args()
    destination = (args.output or Path.cwd() / "Reproduced_Figures" / f"{figure_dir.name}.pdf").resolve()
    with TemporaryDirectory(prefix="aquaculture-analysis-") as tmp:
        work = (args.workdir or Path(tmp)).resolve()
        upstream = args.local_inputs.resolve() if args.local_inputs else None
        prepare(work, upstream)
        if not args.plot_only:
            analyze(work, figure_dir.name, upstream is not None)
        export(work, figure_dir, destination)

