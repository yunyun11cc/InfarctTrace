"""ICML 2026 (Habib et al.) GOTabPFN 4×50 无泄露复现实验命令行入口。

示例：
    # 快速冒烟测试（2 次重复 = 8 折，输出到临时目录）
    uv run --locked python archive/experiments/02_feature_selection/repro_icml2026_gotabpfn/main.py --repeats 2 --output-dir <tmp_dir>

    # 正式 4×50（200 折）完整复现、合并对比与出图
    uv run --locked python archive/experiments/02_feature_selection/repro_icml2026_gotabpfn/main.py --repeats 50
"""

import argparse
from importlib import import_module
from pathlib import Path
import sys

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))

config = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.config')
evaluate = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.evaluate')
visualize = import_module('archive.experiments.02_feature_selection.repro_icml2026_gotabpfn.visualize')


STEPS = ('benchmark', 'figures')


def parse_args():
    parser = argparse.ArgumentParser(
        description='复现 ICML 2026 GOTabPFN（GO-LR + NSC-pSP + 冻结 TabPFN）及 Top-8 原始基因反推并与既有方法同口径对比。'
    )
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
        help='复现实验输出目录（默认 archive/outputs/02_feature_selection/repro_icml2026_gotabpfn）。',
    )
    parser.add_argument(
        '--steps',
        nargs='+',
        choices=STEPS,
        default=list(STEPS),
        help='选择执行的步骤：benchmark（交叉验证评估与合并对比表）、figures（绘制对比图）。',
    )
    parser.add_argument(
        '--skip-tabpfn',
        action='store_true',
        help='跳过冻结 TabPFN 推理（仅跑纯 NumPy/SciPy 的 GO-LR + NSC-pSP → L2 及评测 B）。',
    )
    parser.add_argument(
        '--skip-direct-hvg2000',
        action='store_true',
        help='跳过 2,000 维原始 HVG 直输 TabPFN 对照（若 CPU 推理过慢时启用）。',
    )
    return parser.parse_args()


def main():
    args = parse_args()
    output_dir = args.output_dir.resolve()

    # 严格安全护栏：严禁写入或覆盖任何既有归档产物（含 benchmark_4x50、union_22 与 repro_pr2026_mefs）
    forbidden = {
        (config.ROOT / 'archive' / 'outputs' / '01_preprocessing_differential').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'union_22').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'intersection_22').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'intersection_6').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'benchmark_4x50').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '02_feature_selection' / 'repro_pr2026_mefs').resolve(),
        (config.ROOT / 'archive' / 'outputs' / '03_external_validation').resolve(),
    }
    for protected in forbidden:
        if output_dir == protected or protected in output_dir.parents:
            raise ValueError(f'拒绝写入受保护的既有归档目录：{output_dir}')

    if 'benchmark' in args.steps:
        evaluate.run_gotabpfn_benchmark(
            output_dir,
            repeats=args.repeats,
            jobs=args.jobs,
            run_tabpfn=not args.skip_tabpfn,
            run_direct_hvg2000=not args.skip_direct_hvg2000,
        )

    if 'figures' in args.steps:
        visualize.render_all_figures(output_dir)


if __name__ == '__main__':
    main()
