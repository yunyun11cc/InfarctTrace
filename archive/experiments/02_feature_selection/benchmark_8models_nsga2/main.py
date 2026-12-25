"""8 种特征选择模型在 GSE252027 (4×50 零泄露协议) 上的统一筛选与靶点导出主入口。"""

import argparse
from importlib import import_module
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[4]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_cfg = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.config')
_eval = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.evaluate')
_viz = import_module('archive.experiments.02_feature_selection.benchmark_8models_nsga2.visualize')


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description='8-model 4x50 leakage-free feature selection benchmark, AG-NSGA-II, and consensus gene export.'
    )
    parser.add_argument(
        '--steps',
        choices=('all', 'run', 'visualize'),
        default='all',
        help='Execution scope: run (compute tables & report), visualize (plot figures), or all (default).',
    )
    parser.add_argument(
        '--repeats',
        type=int,
        default=_cfg.DEFAULT_REPEATS,
        help=f'Number of 4-fold CV repeats (default: {_cfg.DEFAULT_REPEATS}, total {4 * _cfg.DEFAULT_REPEATS} folds).',
    )
    parser.add_argument(
        '--jobs',
        type=int,
        default=_cfg.DEFAULT_JOBS,
        help=f'Parallel worker processes (default: {_cfg.DEFAULT_JOBS}).',
    )
    parser.add_argument(
        '--output-dir',
        type=Path,
        default=_cfg.DEFAULT_OUTPUT_DIR,
        help=f'Output directory (default: {_cfg.DEFAULT_OUTPUT_DIR}).',
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out_dir = args.output_dir.resolve()
    if args.steps in ('all', 'run'):
        _eval.run_8models_benchmark(out_dir, repeats=args.repeats, jobs=args.jobs)
    if args.steps in ('all', 'visualize'):
        _viz.generate_all_figures(out_dir)


if __name__ == '__main__':
    main()
