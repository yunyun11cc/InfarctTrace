"""阶段二多主流特征选择器 4×50 无泄露基准对比实验命令行入口。

示例：
    # 快速冒烟测试（2 次重复 = 8 折，输出到临时目录或指定目录）
    uv run --locked python archive/experiments/02_feature_selection/benchmark_4x50/main.py --repeats 2

    # 正式 4×50（200 折）完整基准实验与出图
    uv run --locked python archive/experiments/02_feature_selection/benchmark_4x50/main.py --repeats 50
"""

import argparse
from pathlib import Path
import sys

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))

from importlib import import_module

config = import_module('archive.experiments.02_feature_selection.benchmark_4x50.config')
evaluate = import_module('archive.experiments.02_feature_selection.benchmark_4x50.evaluate')
feature_selectors = import_module('archive.experiments.02_feature_selection.benchmark_4x50.feature_selectors')
visualize = import_module('archive.experiments.02_feature_selection.benchmark_4x50.visualize')


STEPS = ('verify', 'benchmark', 'figures')


def parse_args():
    parser = argparse.ArgumentParser(description='运行 5 种主流特征选择器的 4×50 无泄露基准对比实验。')
    parser.add_argument(
        '--repeats',
        type=int,
        default=config.DEFAULT_REPEATS,
        help=f'4 折分层交叉验证重复次数（默认 {config.DEFAULT_REPEATS}，共 200 折）。',
    )
    parser.add_argument(
        '--jobs',
        type=int,
        default=config.DEFAULT_JOBS,
        help=f'并行进程数（默认 {config.DEFAULT_JOBS}）。',
    )
    parser.add_argument(
        '--output-dir',
        type=Path,
        default=config.DEFAULT_OUTPUT_DIR,
        help='基准实验输出目录（默认 archive/outputs/02_feature_selection/benchmark_4x50）。',
    )
    parser.add_argument(
        '--steps',
        nargs='+',
        choices=STEPS,
        default=list(STEPS),
        help='选择执行的步骤：verify（求解器梯度检验）、benchmark（交叉验证评估）、figures（复绘图表）。',
    )
    return parser.parse_args()


def main():
    args = parse_args()
    output_dir = args.output_dir.resolve()

    # 安全护栏：严禁写入任何现有已归档的阶段 01–03 产物目录
    forbidden = {
        (config.ROOT / 'archive' / 'outputs' / '01_preprocessing_differential').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'union_22').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'intersection_22').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'intersection_6').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '03_external_validation').resolve(),
    }
    for protected in forbidden:
        if output_dir == protected or protected in output_dir.parents:
            raise ValueError(f'拒绝写入受保护的既有归档目录：{output_dir}')

    if 'verify' in args.steps:
        check = feature_selectors.verify_graph_solver_numerically(seed=config.SEED)
        print(
            f"[Solver Gradient & KKT Check] PASSED | "
            f"grad_w_rel_err={check['grad_w_rel_error']:.2e}, "
            f"grad_b_rel_err={check['grad_b_rel_error']:.2e}, "
            f"kkt_max_violation={check['kkt_max_violation']:.2e}",
            flush=True,
        )

    if 'benchmark' in args.steps:
        evaluate.run_benchmark(output_dir, repeats=args.repeats, jobs=args.jobs)

    if 'figures' in args.steps:
        visualize.render_all_figures(output_dir)


if __name__ == '__main__':
    main()
