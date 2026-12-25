"""阶段三中文图使用的字体设置。"""

from matplotlib import font_manager


def chinese_font_family():
    """返回兼容公式符号和简体中文的字体列表。"""
    available = {font.name for font in font_manager.fontManager.ttflist}
    for name in (
        'Noto Sans CJK SC',
        'Microsoft YaHei',
        'PingFang SC',
        'Source Han Sans SC',
        'SimHei',
        'Heiti SC',
    ):
        if name in available:
            return ['DejaVu Sans', name]
    raise RuntimeError('未找到中文字体。请安装 Noto Sans CJK SC 后重新运行。')
