"""阶段二图拉普拉斯正则化约束实验：消融分析、基线对照与结果出图。

复用阶段二 union_22 的固定候选池、VST 表达矩阵、200 折重复分层交叉验证和
1,000 次分层 Bootstrap 划分。所有图构建均严格在每个训练折或重采样样本内独立完成，
避免验证集信息泄露；不修改既有的基线排序表和冻结候选表。
"""

import json
from pathlib import Path

from joblib import Parallel, delayed, parallel_config
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patheffects import withStroke
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
import scipy
from scipy.stats import wilcoxon
import sklearn
from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

from .cv_splitter import bootstrap_draws, cv_splits
from .data_loader import read_union_inputs
from .plot_style import (
    BLUE,
    GRAY,
    INK,
    LIGHT,
    ORANGE,
    UNION_BLUE,
    UNION_GRAY,
    UNION_METHODS,
    UNION_RED,
    configure_style,
    union_axes,
)
from .selection import paired_omissions, top_membership
from ..config import (
    CORE_GENES,
    D7_POSITIVES,
    ELASTIC_NET_L1_RATIO,
    FOLDS,
    GRAPH_KNN,
    GRAPH_LAMBDA_DEFAULT,
    GRAPH_LAMBDA_GRID,
    GRAPH_MIN_CORR,
    GRAPH_REG_METHOD,
    LOGISTIC_C,
    SEED,
    TOP_K,
    UNION_SHAPE,
)
from ..methods.m05_graph_regularized import (
    GraphRegularizedLogistic,
    build_coexpression_graph,
    dirichlet_energy,
    subgraph_edge_stats,
)

GRAPH_ACCENT = '#0E7C7B'
GRAPH_LIGHT = '#D5EEEC'


def _format_lambda(value):
    return f'{value:g}'


def _cv_fold_worker(split_id, expression, labels, train, valid, lambda_grid):
    """单个 CV 折内严格在训练集构图并评估全部 lambda_G 取值。"""
    scaler = StandardScaler().fit(expression[train])
    x_train = scaler.transform(expression[train])
    x_valid = scaler.transform(expression[valid])
    y_train = labels[train]
    y_valid = labels[valid]

    laplacian, adjacency = build_coexpression_graph(
        x_train, k=GRAPH_KNN, min_corr=GRAPH_MIN_CORR
    )

    fold_rows = []
    default_selected = None
    for lam_g in lambda_grid:
        model = GraphRegularizedLogistic(lambda_g=lam_g).fit(
            x_train, y_train, laplacian=laplacian, adjacency=adjacency
        )
        coef = model.coef_[0]
        keep = top_membership(np.abs(coef), TOP_K)
        energy = dirichlet_energy(coef, laplacian)
        edges, density = subgraph_edge_stats(adjacency, keep)
        n_active = int(np.count_nonzero(np.abs(coef) > 1e-8))

        if keep.any():
            sub_x = x_train[:, keep]
            sub_lap, sub_adj = (
                build_coexpression_graph(
                    sub_x, k=min(GRAPH_KNN, int(keep.sum()) - 1), min_corr=GRAPH_MIN_CORR
                )
                if keep.sum() > 2 and lam_g > 0
                else (None, None)
            )
            refit = GraphRegularizedLogistic(lambda_g=lam_g).fit(
                sub_x, y_train, laplacian=sub_lap, adjacency=sub_adj
            )
            prob = refit.predict_proba(x_valid[:, keep])[:, 1]
            pred = refit.predict(x_valid[:, keep])
        else:
            prob = np.full(len(valid), float(y_train.mean()))
            pred = prob >= 0.5

        fold_rows.append(
            (
                split_id,
                float(lam_g),
                len(train),
                len(valid),
                int(y_train.sum()),
                int(y_valid.sum()),
                int(keep.sum()),
                n_active,
                float(roc_auc_score(y_valid, prob)),
                float(average_precision_score(y_valid, prob)),
                float(accuracy_score(y_valid, pred)),
                float(energy),
                int(edges),
                float(density),
            )
        )
        if np.isclose(lam_g, GRAPH_LAMBDA_DEFAULT):
            default_selected = np.flatnonzero(keep)

    return split_id, fold_rows, default_selected


def _bootstrap_worker(draw_id, expression, labels, train, lambda_grid, reference_masks):
    """单次分层 Bootstrap 内独立构图，记录各 lambda_G 的重合度与子图连通性。"""
    scaler = StandardScaler().fit(expression[train])
    x_train = scaler.transform(expression[train])
    y_train = labels[train]

    laplacian, adjacency = build_coexpression_graph(
        x_train, k=GRAPH_KNN, min_corr=GRAPH_MIN_CORR
    )
    unique_libs = int(len(np.unique(train)))

    rows = []
    default_selected = None
    for lam_g in lambda_grid:
        model = GraphRegularizedLogistic(lambda_g=lam_g).fit(
            x_train, y_train, laplacian=laplacian, adjacency=adjacency
        )
        coef = model.coef_[0]
        keep = top_membership(np.abs(coef), TOP_K)
        ref = reference_masks[float(lam_g)]
        overlap = int(np.count_nonzero(keep & ref))
        union = int(np.count_nonzero(keep | ref))
        jaccard = float(overlap / union) if union else np.nan
        energy = dirichlet_energy(coef, laplacian)
        edges, density = subgraph_edge_stats(adjacency, keep)
        n_active = int(np.count_nonzero(np.abs(coef) > 1e-8))
        rows.append(
            (
                draw_id,
                float(lam_g),
                int(keep.sum()),
                n_active,
                unique_libs,
                jaccard,
                float(energy),
                int(edges),
                float(density),
            )
        )
        if np.isclose(lam_g, GRAPH_LAMBDA_DEFAULT):
            default_selected = np.flatnonzero(keep)

    return draw_id, rows, default_selected


def _paired_wilcoxon(x, y):
    """计算配对 Wilcoxon 符号秩检验双侧 P 值与差值均值。"""
    diff = np.asarray(x, dtype=float) - np.asarray(y, dtype=float)
    valid = np.isfinite(diff)
    diff = diff[valid]
    if len(diff) == 0 or np.allclose(diff, 0.0):
        return {'n': int(len(diff)), 'mean_diff': 0.0, 'p_value': 1.0}
    stat = wilcoxon(diff, zero_method='wilcox', alternative='two-sided')
    return {
        'n': int(len(diff)),
        'mean_diff': float(diff.mean()),
        'median_diff': float(np.median(diff)),
        'p_value': float(stat.pvalue),
    }


def run_experiment(selection_dir, output, cv_repeats, bootstrap_repeats, jobs):
    """执行图拉普拉斯正则化全队列拟合、文库扰动、lambda 消融与基线对照分析。"""
    candidates, days, matrix = read_union_inputs(selection_dir)
    labels = days.eq(7).to_numpy()
    expression = np.ascontiguousarray(matrix.to_numpy(), dtype=float)
    if expression.shape != UNION_SHAPE or int(labels.sum()) != D7_POSITIVES:
        raise ValueError('图正则化实验需要 union_22 的 22 份文库、4 个 D7 正类与 3,907 个并集基因')

    tables = output / 'tables'
    reports = output / 'reports'
    tables.mkdir(parents=True, exist_ok=True)
    reports.mkdir(parents=True, exist_ok=True)

    # 1. 全队列共表达图与各 lambda_G 下的全样本参考解。
    x_full = StandardScaler().fit_transform(expression)
    lap_full, adj_full = build_coexpression_graph(
        x_full, k=GRAPH_KNN, min_corr=GRAPH_MIN_CORR
    )
    degrees_full = np.asarray(adj_full.sum(axis=1)).ravel()
    neighbor_counts = np.diff(adj_full.indptr)

    full_models = {}
    reference_masks = {}
    full_sweep_stats = []
    for lam_g in GRAPH_LAMBDA_GRID:
        model = GraphRegularizedLogistic(lambda_g=lam_g).fit(
            x_full, labels, laplacian=lap_full, adjacency=adj_full
        )
        coef = model.coef_[0]
        keep = top_membership(np.abs(coef), TOP_K)
        edges, density = subgraph_edge_stats(adj_full, keep)
        full_models[float(lam_g)] = model
        reference_masks[float(lam_g)] = keep
        full_sweep_stats.append(
            {
                'lambda_g': float(lam_g),
                'n_iter': int(model.n_iter_),
                'active_features': int(np.count_nonzero(np.abs(coef) > 1e-8)),
                'selected_top_k': int(keep.sum()),
                'dirichlet_energy': float(dirichlet_energy(coef, lap_full)),
                'subgraph_edges': int(edges),
                'subgraph_density': float(density),
            }
        )

    # 2. 八次配对文库删减扰动（默认 lambda_G = 1.0）。
    omission_counts = np.zeros(len(candidates), dtype=int)
    omission_details = []
    ref_default = reference_masks[float(GRAPH_LAMBDA_DEFAULT)]
    for fit_id, (d3_gsm, d7_gsm) in enumerate(paired_omissions(days), start=1):
        keep_libs = ~days.index.isin([d3_gsm, d7_gsm])
        x_sub = StandardScaler().fit_transform(expression[keep_libs])
        y_sub = labels[keep_libs]
        lap_sub, adj_sub = build_coexpression_graph(
            x_sub, k=GRAPH_KNN, min_corr=GRAPH_MIN_CORR
        )
        sub_model = GraphRegularizedLogistic(lambda_g=GRAPH_LAMBDA_DEFAULT).fit(
            x_sub, y_sub, laplacian=lap_sub, adjacency=adj_sub
        )
        keep = top_membership(np.abs(sub_model.coef_[0]), TOP_K)
        omission_counts[keep] += 1
        overlap = int(np.count_nonzero(keep & ref_default))
        union = int(np.count_nonzero(keep | ref_default))
        omission_details.append(
            {
                '重抽样编号': fit_id,
                '排除D3': d3_gsm,
                '排除D7': d7_gsm,
                '入选基因数': int(keep.sum()),
                '与全样本名单Jaccard': float(overlap / union) if union else None,
                '归一化Dirichlet能量': float(dirichlet_energy(sub_model.coef_[0], lap_sub)),
            }
        )

    # 3. 并行执行 200 折重复分层 CV 与 1,000 次分层 Bootstrap 的 lambda_G 消融。
    splits = list(cv_splits(labels, cv_repeats))
    draws = bootstrap_draws(labels, bootstrap_repeats)
    cv_counts_default = np.zeros(len(candidates), dtype=int)
    boot_counts_default = np.zeros(len(candidates), dtype=int)
    cv_rows = []
    boot_rows = []

    with parallel_config(backend='loky', inner_max_num_threads=1):
        with Parallel(n_jobs=jobs, return_as='generator_unordered') as parallel:
            cv_jobs = (
                delayed(_cv_fold_worker)(
                    split_id, expression, labels, train, valid, GRAPH_LAMBDA_GRID
                )
                for split_id, (train, valid) in enumerate(splits, 1)
            )
            for done, (_, rows, selected_idx) in enumerate(parallel(cv_jobs), 1):
                cv_rows.extend(rows)
                if selected_idx is not None:
                    cv_counts_default[selected_idx] += 1
                if done % 50 == 0 or done == len(splits):
                    print(f'Graph-Reg CV: {done}/{len(splits)} folds', flush=True)

            boot_jobs = (
                delayed(_bootstrap_worker)(
                    draw_id, expression, labels, train, GRAPH_LAMBDA_GRID, reference_masks
                )
                for draw_id, train in enumerate(draws, 1)
            )
            for done, (_, rows, selected_idx) in enumerate(parallel(boot_jobs), 1):
                boot_rows.extend(rows)
                if selected_idx is not None:
                    boot_counts_default[selected_idx] += 1
                if done % 100 == 0 or done == len(draws):
                    print(f'Graph-Reg Bootstrap: {done}/{len(draws)} draws', flush=True)

    cv_detail = pd.DataFrame(
        cv_rows,
        columns=[
            'Split',
            'Lambda_G',
            'N_train',
            'N_valid',
            'D7_train',
            'D7_valid',
            'Selected',
            'Active_features',
            'AUROC',
            'AUPRC_AP',
            'Accuracy',
            'Dirichlet_energy',
            'Subgraph_edges',
            'Subgraph_density',
        ],
    ).sort_values(['Lambda_G', 'Split'])
    cv_detail['Repeat'] = (cv_detail['Split'] - 1) // FOLDS + 1
    cv_detail['Fold'] = (cv_detail['Split'] - 1) % FOLDS + 1
    cv_detail.to_csv(tables / 'lambda_sweep_cv_folds.tsv', sep='\t', index=False)

    cv_summary = (
        cv_detail.groupby('Lambda_G', sort=True)[
            ['AUROC', 'AUPRC_AP', 'Accuracy', 'Active_features', 'Dirichlet_energy', 'Subgraph_edges', 'Subgraph_density']
        ]
        .agg(['mean', 'std'])
    )
    cv_summary.columns = ['_'.join(col) for col in cv_summary.columns]
    cv_summary.to_csv(tables / 'lambda_sweep_cv_summary.tsv', sep='\t')

    boot_detail = pd.DataFrame(
        boot_rows,
        columns=[
            'Draw',
            'Lambda_G',
            'Selected',
            'Active_features',
            'Unique_libraries',
            'Jaccard',
            'Dirichlet_energy',
            'Subgraph_edges',
            'Subgraph_density',
        ],
    ).sort_values(['Lambda_G', 'Draw'])
    boot_detail.to_csv(tables / 'lambda_sweep_bootstrap_jaccard.tsv', sep='\t', index=False)

    boot_summary = boot_detail.groupby('Lambda_G', sort=True).agg(
        Jaccard_median=('Jaccard', 'median'),
        Jaccard_q25=('Jaccard', lambda s: float(np.quantile(s, 0.25))),
        Jaccard_q75=('Jaccard', lambda s: float(np.quantile(s, 0.75))),
        Jaccard_mean=('Jaccard', 'mean'),
        Jaccard_std=('Jaccard', 'std'),
        Active_features_mean=('Active_features', 'mean'),
        Dirichlet_energy_mean=('Dirichlet_energy', 'mean'),
        Dirichlet_energy_std=('Dirichlet_energy', 'std'),
        Subgraph_edges_mean=('Subgraph_edges', 'mean'),
        Subgraph_density_mean=('Subgraph_density', 'mean'),
    )
    boot_summary.to_csv(tables / 'lambda_sweep_bootstrap_summary.tsv', sep='\t')

    # 4. 基因级图正则化排序表（合并全队列系数、扰动频率、CV 与 Bootstrap 入选频率及与原 EN 对照）。
    resampling_tables = selection_dir / 'resampling/tables'
    baseline_boot_prob = pd.read_csv(
        resampling_tables / 'bootstrap_selection_probability.tsv', sep='\t', index_col='基因ID'
    )
    coef_zero = full_models[0.0].coef_[0]
    coef_default = full_models[float(GRAPH_LAMBDA_DEFAULT)].coef_[0]
    gene_table = pd.DataFrame(
        {
            '基因符号': candidates['基因符号'],
            '是否冻结核心基因': candidates['基因符号'].isin(CORE_GENES),
            '共表达图邻居数': neighbor_counts,
            '共表达图加权度': degrees_full,
            '弹性网络_FISTA全样本系数': coef_zero,
            '图正则弹性网络全样本系数': coef_default,
            '图正则弹性网络系数绝对值': np.abs(coef_default),
            '图正则弹性网络全样本入选': ref_default,
            '配对删减入选频率': omission_counts / len(omission_details),
            'CV入选频率': cv_counts_default / len(splits),
            'Bootstrap入选概率': boot_counts_default / len(draws),
            '原弹性网络Bootstrap入选概率': baseline_boot_prob.loc[candidates.index, 'ElasticNet'],
            '原LASSO_Bootstrap入选概率': baseline_boot_prob.loc[candidates.index, 'LASSO'],
            '原随机森林Bootstrap入选概率': baseline_boot_prob.loc[candidates.index, '随机森林'],
            '原均值差Bootstrap入选概率': baseline_boot_prob.loc[candidates.index, '均值差'],
        },
        index=candidates.index,
    )
    gene_table['相对原弹性网络入选率提升'] = (
        gene_table['Bootstrap入选概率'] - gene_table['原弹性网络Bootstrap入选概率']
    )
    gene_table = gene_table.sort_values(
        ['Bootstrap入选概率', '图正则弹性网络系数绝对值', '基因ID'],
        ascending=[False, False, True],
    )
    gene_table.insert(0, '图正则排名', np.arange(1, len(gene_table) + 1))
    gene_table.to_csv(
        tables / 'graph_en_feature_ranking.tsv',
        sep='\t',
        encoding='utf-8-sig',
        float_format='%.10g',
    )

    # 5. 与阶段二基线方法的统一对比表与配对统计检验。
    base_cv_folds = pd.read_csv(resampling_tables / 'cv_fold_metrics.tsv', sep='\t')
    base_cv_summary = pd.read_csv(resampling_tables / 'cv_summary.tsv', sep='\t', index_col='Method')
    base_boot_j = pd.read_csv(resampling_tables / 'bootstrap_jaccard.tsv', sep='\t')

    default_cv = cv_detail.loc[np.isclose(cv_detail['Lambda_G'], GRAPH_LAMBDA_DEFAULT)].sort_values('Split')
    default_boot = boot_detail.loc[np.isclose(boot_detail['Lambda_G'], GRAPH_LAMBDA_DEFAULT)].sort_values('Draw')

    comparison_rows = []
    for method_key, display_name in [
        ('均值差', 'VST 均值差'),
        ('LASSO', 'LASSO'),
        ('ElasticNet', '弹性网络'),
        ('随机森林', '随机森林'),
    ]:
        j_vals = base_boot_j.loc[base_boot_j['Method'].eq(method_key), 'Jaccard'].to_numpy()
        has_cv = method_key in base_cv_summary.index
        comparison_rows.append(
            {
                'Method_key': method_key,
                'Method_label': display_name,
                'AUROC_mean': float(base_cv_summary.loc[method_key, 'AUROC_mean']) if has_cv else np.nan,
                'AUROC_std': float(base_cv_summary.loc[method_key, 'AUROC_std']) if has_cv else np.nan,
                'AUPRC_AP_mean': float(base_cv_summary.loc[method_key, 'AUPRC_AP_mean']) if has_cv else np.nan,
                'AUPRC_AP_std': float(base_cv_summary.loc[method_key, 'AUPRC_AP_std']) if has_cv else np.nan,
                'Accuracy_mean': float(base_cv_summary.loc[method_key, 'Accuracy_mean']) if has_cv else np.nan,
                'Accuracy_std': float(base_cv_summary.loc[method_key, 'Accuracy_std']) if has_cv else np.nan,
                'Bootstrap_Jaccard_median': float(np.median(j_vals)),
                'Bootstrap_Jaccard_mean': float(np.mean(j_vals)),
                'Bootstrap_Jaccard_std': float(np.std(j_vals, ddof=1)),
            }
        )

    comparison_rows.append(
        {
            'Method_key': GRAPH_REG_METHOD,
            'Method_label': f'{GRAPH_REG_METHOD} (λG={_format_lambda(GRAPH_LAMBDA_DEFAULT)})',
            'AUROC_mean': float(default_cv['AUROC'].mean()),
            'AUROC_std': float(default_cv['AUROC'].std(ddof=1)),
            'AUPRC_AP_mean': float(default_cv['AUPRC_AP'].mean()),
            'AUPRC_AP_std': float(default_cv['AUPRC_AP'].std(ddof=1)),
            'Accuracy_mean': float(default_cv['Accuracy'].mean()),
            'Accuracy_std': float(default_cv['Accuracy'].std(ddof=1)),
            'Bootstrap_Jaccard_median': float(default_boot['Jaccard'].median()),
            'Bootstrap_Jaccard_mean': float(default_boot['Jaccard'].mean()),
            'Bootstrap_Jaccard_std': float(default_boot['Jaccard'].std(ddof=1)),
        }
    )
    comparison = pd.DataFrame(comparison_rows)
    comparison.to_csv(tables / 'method_comparison_summary.tsv', sep='\t', index=False)

    # 配对检验：图正则弹性网络（λG=1） vs 原 ElasticNet / 原 LASSO / 自身 λG=0 消融基线。
    en_cv = base_cv_folds.loc[base_cv_folds['Method'].eq('ElasticNet')].sort_values('Split')
    lasso_cv = base_cv_folds.loc[base_cv_folds['Method'].eq('LASSO')].sort_values('Split')
    zero_cv = cv_detail.loc[np.isclose(cv_detail['Lambda_G'], 0.0)].sort_values('Split')
    en_boot = base_boot_j.loc[base_boot_j['Method'].eq('ElasticNet')].sort_values('Draw')
    zero_boot = boot_detail.loc[np.isclose(boot_detail['Lambda_G'], 0.0)].sort_values('Draw')

    tests = {
        'vs_sklearn_ElasticNet_CV_AUROC': _paired_wilcoxon(default_cv['AUROC'], en_cv['AUROC']),
        'vs_sklearn_ElasticNet_CV_AUPRC': _paired_wilcoxon(default_cv['AUPRC_AP'], en_cv['AUPRC_AP']),
        'vs_sklearn_LASSO_CV_AUROC': _paired_wilcoxon(default_cv['AUROC'], lasso_cv['AUROC']),
        'vs_FISTA_lambda0_CV_AUROC': _paired_wilcoxon(default_cv['AUROC'], zero_cv['AUROC']),
        'vs_FISTA_lambda0_CV_AUPRC': _paired_wilcoxon(default_cv['AUPRC_AP'], zero_cv['AUPRC_AP']),
        'vs_sklearn_ElasticNet_Bootstrap_Jaccard': _paired_wilcoxon(
            default_boot['Jaccard'], en_boot['Jaccard']
        ),
        'vs_FISTA_lambda0_Bootstrap_Jaccard': _paired_wilcoxon(
            default_boot['Jaccard'], zero_boot['Jaccard']
        ),
    }

    summary = {
        'method': GRAPH_REG_METHOD,
        'formulation': 'balanced logistic loss + lam1*||w||_1 + (lam2/2)*||w||_2^2 + (lam_g/2)*w^T L w',
        'laplacian': 'symmetric normalized Laplacian L = I_nz - D^{-1/2} W D^{-1/2} on training-fold positive co-expression k-NN graph',
        'solver': 'FISTA with adaptive gradient restart (O’Donoghue & Candes, 2015)',
        'versions': {
            'numpy': np.__version__,
            'scipy': scipy.__version__,
            'scikit-learn': sklearn.__version__,
        },
        'hyperparameters': {
            'C': LOGISTIC_C,
            'l1_ratio': ELASTIC_NET_L1_RATIO,
            'k_neighbors': GRAPH_KNN,
            'min_corr': GRAPH_MIN_CORR,
            'lambda_g_default': GRAPH_LAMBDA_DEFAULT,
            'lambda_g_grid': list(GRAPH_LAMBDA_GRID),
            'top_k': TOP_K,
            'seed': SEED,
        },
        'full_cohort_graph': {
            'nodes': int(adj_full.shape[0]),
            'edges': int(adj_full.nnz // 2),
            'isolated_nodes': int(np.count_nonzero(neighbor_counts == 0)),
            'mean_degree': float(neighbor_counts.mean()),
            'median_degree': float(np.median(neighbor_counts)),
            'density': float((adj_full.nnz // 2) / (adj_full.shape[0] * (adj_full.shape[0] - 1) / 2)),
        },
        'full_cohort_sweep': full_sweep_stats,
        'paired_omissions': omission_details,
        'cv_splits': len(splits),
        'bootstrap_repeats': len(draws),
        'paired_wilcoxon_tests': tests,
    }
    (reports / 'graph_regularization_summary.json').write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + '\n',
        encoding='utf-8',
    )
    print(f'Completed graph regularization experiment: {output}', flush=True)


def _draw_lambda_ablation(cv_summary, boot_summary, summary):
    """图 1：图正则化强度 λ_G 消融实验（CV 判别、Bootstrap 稳定性、图平滑度与子网连通性）。"""
    lambdas = cv_summary.index.to_numpy(dtype=float)
    x = np.arange(len(lambdas))
    x_labels = [_format_lambda(v) for v in lambdas]
    default_idx = int(np.argmin(np.abs(lambdas - GRAPH_LAMBDA_DEFAULT)))
    n_splits = summary['cv_splits']

    fig = plt.figure(figsize=(13.2, 5.1))
    fig.text(
        0.055,
        0.935,
        '图拉普拉斯正则化强度（λG）消融实验与网络平滑验证',
        fontsize=16,
        fontweight='bold',
        color=INK,
    )
    grid = fig.add_gridspec(
        1, 3, left=0.055, right=0.955, top=0.80, bottom=0.19, wspace=0.32
    )
    ax_cv = fig.add_subplot(grid[0, 0])
    ax_boot = fig.add_subplot(grid[0, 1])
    ax_smooth = fig.add_subplot(grid[0, 2])

    # Panel A: CV AUROC & AUPRC
    ax_cv.axvspan(default_idx - 0.32, default_idx + 0.32, color=GRAPH_LIGHT, alpha=0.7, zorder=0)
    auroc_mean = cv_summary['AUROC_mean'].to_numpy()
    auroc_se = cv_summary['AUROC_std'].to_numpy() / np.sqrt(n_splits)
    auprc_mean = cv_summary['AUPRC_AP_mean'].to_numpy()
    auprc_se = cv_summary['AUPRC_AP_std'].to_numpy() / np.sqrt(n_splits)

    ax_cv.fill_between(x, auroc_mean - auroc_se, auroc_mean + auroc_se, color=GRAPH_ACCENT, alpha=0.16)
    ax_cv.plot(
        x, auroc_mean, marker='o', ms=5.5, lw=2.0, color=GRAPH_ACCENT, label='AUROC（均值 ± SE）', zorder=4
    )
    ax_cv.fill_between(x, auprc_mean - auprc_se, auprc_mean + auprc_se, color=UNION_BLUE, alpha=0.14)
    ax_cv.plot(
        x, auprc_mean, marker='s', ms=5.0, lw=1.8, color=UNION_BLUE, label='AUPRC（均值 ± SE）', zorder=4
    )
    ax_cv.axhline(auroc_mean[0], color=GRAPH_ACCENT, ls=':', lw=1.0, alpha=0.65)
    ax_cv.axhline(auprc_mean[0], color=UNION_BLUE, ls=':', lw=1.0, alpha=0.65)
    ax_cv.annotate(
        f'{auroc_mean[default_idx]:.3f}',
        (default_idx, auroc_mean[default_idx]),
        xytext=(0, 8),
        textcoords='offset points',
        ha='center',
        fontsize=8.5,
        fontweight='bold',
        color=GRAPH_ACCENT,
    )
    ax_cv.annotate(
        f'{auprc_mean[default_idx]:.3f}',
        (default_idx, auprc_mean[default_idx]),
        xytext=(0, -14),
        textcoords='offset points',
        ha='center',
        fontsize=8.5,
        fontweight='bold',
        color=UNION_BLUE,
    )
    ax_cv.set(
        xticks=x,
        xticklabels=x_labels,
        ylim=(0.885, 0.995),
        xlabel='图正则化权重 λG',
        ylabel='200 折交叉验证指标',
    )
    ax_cv.set_title('A   交叉验证判别性能', loc='left', fontsize=11, fontweight='bold', pad=12)
    ax_cv.legend(loc='lower left', fontsize=8)
    union_axes(ax_cv, 'y')

    # Panel B: Bootstrap Jaccard stability
    ax_boot.axvspan(default_idx - 0.32, default_idx + 0.32, color=GRAPH_LIGHT, alpha=0.7, zorder=0)
    j_med = boot_summary['Jaccard_median'].to_numpy()
    j_q25 = boot_summary['Jaccard_q25'].to_numpy()
    j_q75 = boot_summary['Jaccard_q75'].to_numpy()
    j_mean = boot_summary['Jaccard_mean'].to_numpy()

    ax_boot.fill_between(x, j_q25, j_q75, color=GRAPH_ACCENT, alpha=0.18, label='四分位距（IQR）')
    ax_boot.plot(
        x, j_med, marker='o', ms=5.8, lw=2.1, color=GRAPH_ACCENT, label='Jaccard 中位数', zorder=4
    )
    ax_boot.plot(
        x, j_mean, marker='^', ms=4.8, lw=1.5, ls='--', color=INK, label='Jaccard 均值', zorder=4
    )
    ax_boot.axhline(j_med[0], color=UNION_GRAY, ls=':', lw=1.1, label=f'无图约束中位数（{j_med[0]:.3f}）')
    ax_boot.annotate(
        f'均值峰值 {j_mean[default_idx]:.3f}',
        (default_idx, j_mean[default_idx]),
        xytext=(0, 12),
        textcoords='offset points',
        ha='center',
        fontsize=8.5,
        fontweight='bold',
        color=INK,
        path_effects=[withStroke(linewidth=2.2, foreground='white')],
    )
    ax_boot.set(
        xticks=x,
        xticklabels=x_labels,
        ylim=(0.05, 0.34),
        xlabel='图正则化权重 λG',
        ylabel='与全队列前 20 名的 Jaccard 重合度',
    )
    ax_boot.set_title('B   1,000 次重采样筛选稳定性', loc='left', fontsize=11, fontweight='bold', pad=12)
    ax_boot.legend(loc='lower left', fontsize=8)
    union_axes(ax_boot, 'y')

    # Panel C: Normalized Dirichlet energy & subgraph edge density
    ax_smooth.axvspan(default_idx - 0.32, default_idx + 0.32, color=GRAPH_LIGHT, alpha=0.7, zorder=0)
    energy = boot_summary['Dirichlet_energy_mean'].to_numpy()
    density = boot_summary['Subgraph_density_mean'].to_numpy() * 100.0

    line1 = ax_smooth.plot(
        x, energy, marker='o', ms=5.5, lw=2.0, color=UNION_BLUE, label='归一化 Dirichlet 能量（左轴）', zorder=4
    )
    ax_smooth.set(
        xticks=x,
        xticklabels=x_labels,
        ylim=(0, max(energy) * 1.18),
        xlabel='图正则化权重 λG',
        ylabel='归一化图平滑能量  wᵀLw / ‖w‖₂²',
    )
    ax_smooth.yaxis.label.set_color(UNION_BLUE)
    ax_smooth.tick_params(axis='y', colors=UNION_BLUE)
    union_axes(ax_smooth, 'y')

    ax_right = ax_smooth.twinx()
    line2 = ax_right.plot(
        x, density, marker='D', ms=5.0, lw=1.9, color=UNION_RED, label='选中前 20 基因共表达边密度（右轴）', zorder=4
    )
    ax_right.set_ylabel('前 20 基因共表达子图边密度（%）', color=UNION_RED, fontsize=9.5)
    ax_right.set_ylim(0, max(density) * 1.32)
    ax_right.tick_params(axis='y', colors=UNION_RED, labelsize=8.5)
    ax_right.spines['top'].set_visible(False)
    ax_right.spines['right'].set_visible(True)
    ax_right.spines['right'].set_color(UNION_RED)
    ax_right.spines['right'].set_linewidth(0.8)

    ax_smooth.set_title('C   权重图平滑度与模块连通性', loc='left', fontsize=11, fontweight='bold', pad=12)
    handles = line1 + line2
    ax_smooth.legend(handles, [h.get_label() for h in handles], loc='upper center', fontsize=7.8)

    fig.text(
        0.055,
        0.045,
        f'浅青色竖带标示默认设置 λG = {_format_lambda(GRAPH_LAMBDA_DEFAULT)}（正共表达 k-NN 图，k = {GRAPH_KNN}，r ≥ {GRAPH_MIN_CORR:g}；每折与每次重采样均仅在训练集独立构图）。',
        fontsize=8.5,
        color=GRAY,
    )
    return fig


def _draw_vs_baselines(comparison, base_boot_j, graph_boot_j, gene_table):
    """图 2：图正则弹性网络与阶段二基线方法的综合性能、稳定性及高频基因对照。"""
    fig = plt.figure(figsize=(13.0, 7.6))
    fig.text(
        0.055,
        0.945,
        '图正则化弹性网络与阶段二基线方法综合对比',
        fontsize=17,
        fontweight='bold',
        color=INK,
    )
    grid = fig.add_gridspec(
        2,
        2,
        left=0.085,
        right=0.965,
        top=0.855,
        bottom=0.115,
        width_ratios=(1.08, 1.0),
        height_ratios=(1.0, 1.15),
        wspace=0.30,
        hspace=0.40,
    )
    ax_cv = fig.add_subplot(grid[0, 0])
    ax_boot = fig.add_subplot(grid[1, 0])
    ax_genes = fig.add_subplot(grid[:, 1])

    # Panel A: 200-fold CV metrics grouped bar chart
    clf_rows = comparison.dropna(subset=['AUROC_mean']).reset_index(drop=True)
    metrics = [('AUROC_mean', 'AUROC', UNION_BLUE), ('AUPRC_AP_mean', 'AUPRC', '#596f80'), ('Accuracy_mean', '准确率', UNION_GRAY)]
    y_pos = np.arange(len(clf_rows))
    bar_h = 0.25
    for idx, (col, label, color) in enumerate(metrics):
        offset = (idx - 1) * bar_h
        vals = clf_rows[col].to_numpy()
        bar_colors = [
            GRAPH_ACCENT if row['Method_key'] == GRAPH_REG_METHOD and idx == 0
            else ('#2E9E9C' if row['Method_key'] == GRAPH_REG_METHOD and idx == 1
                  else ('#7CC6C4' if row['Method_key'] == GRAPH_REG_METHOD else color))
            for _, row in clf_rows.iterrows()
        ]
        bars = ax_cv.barh(y_pos + offset, vals, height=bar_h * 0.9, color=bar_colors, label=label)
        for bar, val, (_, row) in zip(bars, vals, clf_rows.iterrows()):
            is_graph = row['Method_key'] == GRAPH_REG_METHOD
            ax_cv.text(
                val + 0.006,
                bar.get_y() + bar.get_height() / 2,
                f'{val:.3f}',
                va='center',
                ha='left',
                fontsize=7.8,
                fontweight='bold' if is_graph else 'normal',
                color=GRAPH_ACCENT if is_graph else INK,
            )

    short_labels = [
        'LASSO',
        '弹性网络',
        '随机森林',
        f'图正则弹性网络\n(λG={_format_lambda(GRAPH_LAMBDA_DEFAULT)})',
    ]
    ax_cv.set(
        xlim=(0.74, 1.045),
        ylim=(len(clf_rows) - 0.5, -0.5),
        yticks=y_pos,
        yticklabels=short_labels,
        xlabel='200 折重复分层交叉验证均值',
    )
    ax_cv.set_title('A   分类判别性能对比（4 折 × 50 次）', loc='left', fontsize=11, fontweight='bold', pad=12)
    ax_cv.legend(loc='upper right', fontsize=8, frameon=True, facecolor='white', framealpha=0.95, edgecolor=LIGHT)
    union_axes(ax_cv, 'x')
    ax_cv.tick_params(axis='y', length=0, pad=6)
    ax_cv.get_yticklabels()[-1].set(color=GRAPH_ACCENT, fontweight='bold')

    # Panel B: 1,000-Bootstrap Jaccard raincloud comparison (all 5 methods)
    order = [
        ('均值差', 'VST 均值差', UNION_BLUE),
        ('LASSO', 'LASSO', '#596f80'),
        ('ElasticNet', '弹性网络', UNION_GRAY),
        ('随机森林', '随机森林', UNION_RED),
        (GRAPH_REG_METHOD, f'图正则弹性网络\n(λG={_format_lambda(GRAPH_LAMBDA_DEFAULT)})', GRAPH_ACCENT),
    ]
    groups = []
    for key, _, _ in order:
        if key == GRAPH_REG_METHOD:
            vals = graph_boot_j.loc[np.isclose(graph_boot_j['Lambda_G'], GRAPH_LAMBDA_DEFAULT), 'Jaccard'].to_numpy()
        else:
            vals = base_boot_j.loc[base_boot_j['Method'].eq(key), 'Jaccard'].to_numpy()
        groups.append(vals)

    positions = np.arange(len(order))
    violins = ax_boot.violinplot(
        groups, positions=positions, orientation='horizontal', side='low', widths=0.66, showextrema=False
    )
    for body, (_, _, color) in zip(violins['bodies'], order, strict=True):
        body.set_facecolor(color)
        body.set_edgecolor(color)
        body.set_alpha(0.32)
        body.set_linewidth(0.75)

    boxes = ax_boot.boxplot(
        groups,
        positions=positions + 0.11,
        orientation='horizontal',
        widths=0.19,
        patch_artist=True,
        manage_ticks=False,
        zorder=3,
        medianprops={'color': INK, 'linewidth': 1.4},
        flierprops={'marker': '.', 'markersize': 2.0, 'alpha': 0.30, 'markeredgecolor': UNION_GRAY},
    )
    for pos, vals, box, (_, _, color) in zip(positions, groups, boxes['boxes'], order, strict=True):
        box.set(facecolor=color, edgecolor=INK, alpha=0.65, linewidth=0.8)
        ax_boot.text(
            1.02,
            pos,
            f'均值 {np.mean(vals):.3f}\n中位 {np.median(vals):.3f}',
            transform=ax_boot.get_yaxis_transform(),
            color=color,
            fontsize=7.6,
            va='center',
            linespacing=1.18,
            fontweight='bold',
        )
    ax_boot.set(
        xlim=(0, 1.0),
        ylim=(len(order) - 0.52, -0.52),
        yticks=positions,
        yticklabels=[label for _, label, _ in order],
        xticks=np.linspace(0, 1, 6),
        xlabel='1,000 次自助重采样 Jaccard 重合度',
    )
    ax_boot.set_title('B   特征子集稳定性对比（1,000 次 Bootstrap）', loc='left', fontsize=11, fontweight='bold', pad=12)
    union_axes(ax_boot, 'x')
    ax_boot.tick_params(axis='y', length=0, pad=6)
    ax_boot.get_yticklabels()[-1].set(color=GRAPH_ACCENT, fontweight='bold')

    # Panel C: Top-18 genes dumbbell chart (Graph-EN vs ElasticNet Bootstrap frequency)
    top_genes = gene_table.head(18).copy()
    symbols = top_genes['基因符号'].fillna(top_genes.index.to_series()).tolist()
    g_prob = top_genes['Bootstrap入选概率'].to_numpy()
    e_prob = top_genes['原弹性网络Bootstrap入选概率'].to_numpy()
    rows = np.arange(len(top_genes))

    for row, (sym, gp, ep) in enumerate(zip(symbols, g_prob, e_prob)):
        if sym in CORE_GENES:
            ax_genes.axhspan(row - 0.44, row + 0.44, color='#f8eeea', lw=0, zorder=0)
        line_color = GRAPH_ACCENT if gp >= ep else UNION_GRAY
        ax_genes.plot([ep, gp], [row, row], color=line_color, lw=1.8, alpha=0.85, zorder=2)

    ax_genes.scatter(
        e_prob, rows, s=36, color=UNION_GRAY, edgecolors='white', linewidths=0.6, label='弹性网络（基线）', zorder=3
    )
    ax_genes.scatter(
        g_prob, rows, s=46, color=GRAPH_ACCENT, edgecolors='white', linewidths=0.7,
        label=f'图正则弹性网络 (λG={_format_lambda(GRAPH_LAMBDA_DEFAULT)})', zorder=4
    )
    for row, (gp, ep) in enumerate(zip(g_prob, e_prob)):
        delta = gp - ep
        anchor = max(gp, ep)
        if abs(delta) >= 0.015:
            sign = '+' if delta > 0 else '−'
            ax_genes.text(
                anchor + 0.018,
                row,
                f'{sign}{abs(delta):.1%}',
                va='center',
                ha='left',
                fontsize=7.8,
                fontweight='bold' if delta > 0 else 'normal',
                color=GRAPH_ACCENT if delta > 0 else GRAY,
            )

    max_x = min(1.05, max(float(g_prob.max()), float(e_prob.max())) + 0.16)
    ax_genes.set(
        xlim=(-0.02, max_x),
        ylim=(len(rows) - 0.55, -0.55),
        yticks=rows,
        yticklabels=symbols,
        xlabel='1,000 次自助重采样进入前 20 名的入选概率',
    )
    ax_genes.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax_genes.set_title('C   高频入选前 18 基因：图正则 vs 弹性网络', loc='left', fontsize=11, fontweight='bold', pad=12)
    ax_genes.legend(loc='lower right', fontsize=8, frameon=True, facecolor='white', framealpha=0.92, edgecolor=LIGHT)
    union_axes(ax_genes, 'x')
    ax_genes.spines['left'].set_visible(False)
    ax_genes.tick_params(axis='y', length=0, pad=7)
    for label in ax_genes.get_yticklabels():
        label.set_fontstyle('italic')
        if label.get_text() in CORE_GENES:
            label.set(color=UNION_RED, fontweight='bold')

    fig.text(
        0.055,
        0.032,
        '所有对比方法均共享相同的 22 × 3,907 并集表达矩阵、200 折分层交叉验证划分与 1,000 次分层自助重采样。右图浅橙底色标注阶段二冻结核心基因。',
        fontsize=8.5,
        color=GRAY,
    )
    return fig


def _circular_module_layout(pos_mat, coef_g):
    """将正共表达主模块按谱序列排布在圆周上，孤立/负权重基因置于独立外侧位点，避免标签重叠。"""
    n = pos_mat.shape[0]
    deg = (pos_mat > 0).sum(axis=1)
    connected = np.flatnonzero(deg > 0)
    isolated = np.flatnonzero(deg == 0)

    # 按子图归一化拉普拉斯的第二特征向量（Fiedler 向量）排序，使强相关基因在圆周相邻。
    if len(connected) >= 3:
        sub_w = pos_mat[np.ix_(connected, connected)]
        d = sub_w.sum(axis=1)
        inv_s = np.where(d > 0, 1.0 / np.sqrt(np.maximum(d, 1e-12)), 0.0)
        sub_l = np.eye(len(connected)) - (inv_s[:, None] * sub_w * inv_s[None, :])
        _, evecs = np.linalg.eigh(sub_l)
        order_connected = connected[np.argsort(evecs[:, 1])]
    else:
        order_connected = connected

    pos = np.zeros((n, 2), dtype=float)
    angles = {}
    radius = 0.78
    if len(order_connected) > 0:
        start_angle = 0.12 * np.pi
        theta = np.linspace(start_angle, start_angle + 2.0 * np.pi, len(order_connected), endpoint=False)
        for node, ang in zip(order_connected, theta):
            pos[node] = [radius * np.cos(ang), radius * np.sin(ang)]
            angles[int(node)] = float(ang)

    if len(isolated) > 0:
        iso_y = np.linspace(1.02, 1.02 - 0.30 * (len(isolated) - 1), len(isolated))
        for node, y_coord in zip(isolated, iso_y):
            pos[node] = [-1.14, float(y_coord)]
            angles[int(node)] = None

    return pos, angles


def _draw_coexpression_module(selection_dir, gene_table, summary):
    """图 3：图正则弹性网络高频前 20 基因的共表达子网络与权重平滑效应。"""
    candidates, _, matrix = read_union_inputs(selection_dir)
    x_full = StandardScaler().fit_transform(matrix.to_numpy(dtype=float))

    top20 = gene_table.head(TOP_K).copy()
    gene_ids = top20.index.tolist()
    id_to_pos = {gid: i for i, gid in enumerate(candidates.index)}
    indices = [id_to_pos[gid] for gid in gene_ids]
    symbols = top20['基因符号'].fillna(top20.index.to_series()).tolist()
    probs = top20['Bootstrap入选概率'].to_numpy()
    coef_g = top20['图正则弹性网络全样本系数'].to_numpy()

    # 计算这 20 个基因之间的实际正 Pearson 相关矩阵用于子图连边展示（r >= 0.5）。
    sub_x = x_full[:, indices]
    corr_mat = (sub_x.T @ sub_x) / len(sub_x)
    np.fill_diagonal(corr_mat, 0.0)
    pos_mat = np.where(corr_mat >= GRAPH_MIN_CORR, corr_mat, 0.0)
    pos, angles = _circular_module_layout(pos_mat, coef_g)

    fig = plt.figure(figsize=(12.8, 5.9))
    fig.text(
        0.05,
        0.935,
        '图正则弹性网络高频基因的共表达模块与系数平滑效应',
        fontsize=16,
        fontweight='bold',
        color=INK,
    )
    grid = fig.add_gridspec(
        1, 2, left=0.045, right=0.965, top=0.835, bottom=0.19, width_ratios=(1.12, 1.0), wspace=0.22
    )
    ax_net = fig.add_subplot(grid[0, 0])
    ax_coef = fig.add_subplot(grid[0, 1])

    # Panel A: Circular chord co-expression subnetwork of Top-20 genes
    edge_count = 0
    t_curve = np.linspace(0.0, 1.0, 24)
    for i in range(len(indices)):
        for j in range(i + 1, len(indices)):
            r = pos_mat[i, j]
            if r >= GRAPH_MIN_CORR:
                edge_count += 1
                strength = (r - GRAPH_MIN_CORR) / (1.0 - GRAPH_MIN_CORR)
                lw = 0.55 + 1.95 * strength
                alpha = 0.14 + 0.44 * strength
                # 二次贝塞尔曲线向圆心适度弯曲，展示高密度共表达弦图。
                p0, p2 = pos[i], pos[j]
                p1 = 0.22 * (p0 + p2)
                curve = (
                    ((1.0 - t_curve) ** 2)[:, None] * p0
                    + (2.0 * (1.0 - t_curve) * t_curve)[:, None] * p1
                    + (t_curve ** 2)[:, None] * p2
                )
                ax_net.plot(
                    curve[:, 0],
                    curve[:, 1],
                    color=GRAPH_ACCENT if r >= 0.75 else '#8A9CA8',
                    lw=lw,
                    alpha=alpha,
                    zorder=1,
                )

    node_colors = [UNION_RED if c >= 0 else UNION_BLUE for c in coef_g]
    node_sizes = 75 + 460 * probs
    edge_colors = [INK if sym in CORE_GENES else 'white' for sym in symbols]
    edge_widths = [2.0 if sym in CORE_GENES else 1.0 for sym in symbols]
    ax_net.scatter(
        pos[:, 0],
        pos[:, 1],
        s=node_sizes,
        c=node_colors,
        edgecolors=edge_colors,
        linewidths=edge_widths,
        alpha=0.95,
        zorder=3,
    )
    for idx_node, ((x_i, y_i), sym) in enumerate(zip(pos, symbols)):
        is_core = sym in CORE_GENES
        ang = angles[idx_node]
        if ang is None:
            ax_net.text(
                x_i,
                y_i - 0.13,
                f'{sym}\n(孤立负权重)',
                ha='center',
                va='top',
                fontsize=7.8,
                linespacing=1.15,
                fontstyle='italic',
                color=UNION_BLUE,
                zorder=5,
            )
            continue
        lx = 0.93 * np.cos(ang)
        ly = 0.93 * np.sin(ang)
        cos_a = np.cos(ang)
        ha = 'left' if cos_a > 0.15 else ('right' if cos_a < -0.15 else 'center')
        sin_a = np.sin(ang)
        va = 'bottom' if sin_a > 0.75 else ('top' if sin_a < -0.75 else 'center')
        ax_net.text(
            lx,
            ly,
            sym,
            ha=ha,
            va=va,
            fontsize=8.5 if not is_core else 9.5,
            fontstyle='italic',
            fontweight='bold' if is_core else 'normal',
            color=UNION_RED if is_core else INK,
            zorder=5,
            path_effects=[withStroke(linewidth=2.2, foreground='white')],
        )
    ax_net.set(xlim=(-1.44, 1.40), ylim=(-1.16, 1.24), xticks=[], yticks=[])
    ax_net.set_aspect('equal')
    ax_net.spines[:].set_visible(False)
    ax_net.set_facecolor('#FAFBFD')
    ax_net.set_title(
        f'A   高频前 20 基因的正共表达子网络（{edge_count} 条边，r ≥ {GRAPH_MIN_CORR:g}）',
        loc='left',
        fontsize=11,
        fontweight='bold',
        pad=12,
    )
    net_handles = [
        Line2D([], [], marker='o', color='none', mfc=UNION_RED, mec='white', ms=6.8, label='D7 正权重基因'),
        Line2D([], [], marker='o', color='none', mfc=UNION_BLUE, mec='white', ms=6.8, label='非 D7 负权重基因'),
        Line2D([], [], marker='o', color='none', mfc='white', mec=INK, mew=1.6, ms=6.8, label='冻结核心基因'),
        Line2D([], [], color=GRAPH_ACCENT, lw=1.8, label='强共表达（r ≥ 0.75）'),
    ]
    ax_net.legend(
        handles=net_handles,
        loc='upper center',
        bbox_to_anchor=(0.5, -0.02),
        ncols=2,
        fontsize=7.8,
        columnspacing=1.2,
        frameon=False,
    )

    # Panel B: Coefficient comparison λG=0 vs λG=1.0 on Top-16 genes
    show = top20.head(16).copy()
    show_syms = show['基因符号'].fillna(show.index.to_series()).tolist()
    c0 = show['弹性网络_FISTA全样本系数'].to_numpy()
    cg = show['图正则弹性网络全样本系数'].to_numpy()
    y_rows = np.arange(len(show))
    ax_coef.axvline(0, color=INK, lw=0.85, zorder=1)
    h = 0.34
    ax_coef.barh(y_rows - h / 2, c0, height=h, color=UNION_GRAY, alpha=0.82, label='无图约束（λG = 0）', zorder=2)
    ax_coef.barh(
        y_rows + h / 2, cg, height=h, color=GRAPH_ACCENT, alpha=0.90,
        label=f'图正则约束（λG = {_format_lambda(GRAPH_LAMBDA_DEFAULT)}）', zorder=3
    )
    ax_coef.set(
        yticks=y_rows,
        yticklabels=show_syms,
        ylim=(len(y_rows) - 0.5, -0.5),
        xlabel='全队列标准化回归系数 β',
    )
    ax_coef.set_title('B   图拉普拉斯约束前后的权重分布对比', loc='left', fontsize=11, fontweight='bold', pad=12)
    ax_coef.legend(loc='lower right', fontsize=8, frameon=True, facecolor='white', framealpha=0.92, edgecolor=LIGHT)
    union_axes(ax_coef, 'x')
    ax_coef.tick_params(axis='y', length=0, pad=6)
    for tick in ax_coef.get_yticklabels():
        tick.set_fontstyle('italic')
        if tick.get_text() in CORE_GENES:
            tick.set(color=UNION_RED, fontweight='bold')

    full_sweep = {item['lambda_g']: item for item in summary['full_cohort_sweep']}
    e0 = full_sweep[0.0]['dirichlet_energy']
    eg = full_sweep[float(GRAPH_LAMBDA_DEFAULT)]['dirichlet_energy']
    n0 = full_sweep[0.0]['active_features']
    ng = full_sweep[float(GRAPH_LAMBDA_DEFAULT)]['active_features']
    fig.text(
        0.055,
        0.04,
        f'左图节点大小与 Bootstrap 入选率成正比、边宽与 Pearson r 成正比。引入图约束（λG={_format_lambda(GRAPH_LAMBDA_DEFAULT)}）后，非零权重基因数由 {n0} 增至 {ng}，归一化 Dirichlet 能量由 {e0:.3f} 降至 {eg:.3f}。',
        fontsize=8.5,
        color=GRAY,
    )
    return fig


def plot_results(selection_dir, output):
    """读取图正则化实验表与基线重采样表，输出三张中文科研结果图。"""
    tables = output / 'tables'
    reports = output / 'reports'
    figures = output / 'figures'
    figures.mkdir(parents=True, exist_ok=True)

    cv_summary = pd.read_csv(tables / 'lambda_sweep_cv_summary.tsv', sep='\t', index_col='Lambda_G')
    boot_summary = pd.read_csv(tables / 'lambda_sweep_bootstrap_summary.tsv', sep='\t', index_col='Lambda_G')
    graph_boot_j = pd.read_csv(tables / 'lambda_sweep_bootstrap_jaccard.tsv', sep='\t')
    gene_table = pd.read_csv(tables / 'graph_en_feature_ranking.tsv', sep='\t', index_col='基因ID')
    comparison = pd.read_csv(tables / 'method_comparison_summary.tsv', sep='\t')
    summary = json.loads((reports / 'graph_regularization_summary.json').read_text(encoding='utf-8'))
    base_boot_j = pd.read_csv(selection_dir / 'resampling/tables/bootstrap_jaccard.tsv', sep='\t')

    configure_style()
    plt.rcParams.update({'axes.titlesize': 11, 'axes.labelsize': 9.5, 'axes.unicode_minus': False})

    for stem, fig in [
        ('01_graph_lambda_ablation', _draw_lambda_ablation(cv_summary, boot_summary, summary)),
        ('02_graph_vs_baselines', _draw_vs_baselines(comparison, base_boot_j, graph_boot_j, gene_table)),
        ('03_graph_coexpression_module', _draw_coexpression_module(selection_dir, gene_table, summary)),
    ]:
        fig.savefig(figures / f'{stem}.png', dpi=300)
        plt.close(fig)
    print(f'Saved graph regularization figures to {figures}', flush=True)
