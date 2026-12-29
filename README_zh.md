# XRD Peak Analyzer · 本地衍射谱分析

[![Tests](https://github.com/raincury1223-ui/xrd-peak-analyzer/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/raincury1223-ui/xrd-peak-analyzer/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-3776AB.svg)](pyproject.toml)

[English](README.md) · **简体中文**

读取仪器导出的两列 $2\theta$–强度文本，扣除背景，标注衍射峰并计算晶面间距、半高全宽和 Scherrer 相干衍射畴尺寸。所有运算在本地完成。工具只处理 XRD，不调用 AI、在线数据库或图形界面，也不隐藏地平移角度。

![模拟谱中的三个衍射峰。上图为净强度与参考位置，下图为原始信号和 SNIP 背景。](examples/annotated.png)

上图的橙色圆点表示保留的峰，紫色短线表示外部参考位置。下图可检查背景是否切入宽峰。两图的纵轴沿用输入强度单位，各自按数据范围定标。

## 真实实验谱验证

用美国先进光子源（APS）公开的 GSAS-II 教程数据复测 5 组扫描。固定 0.3° 间距会漏掉部分窄而相邻的衍射峰。新版沿用原有的峰高和突出度筛选，默认根据强峰宽度估计最小间距。以绝对角度偏差小于 0.05° 为标准，79 个指定参考位置中，匹配数从 52 增至 64。该计数不衡量所有检出峰的准确率。

![Jadarite 近邻峰与五组实验谱的峰位偏差](validation/comparison.png)

**铜靶 LaB₆ 的 20 个主峰都已检出，只有 5 个落在 0.05° 内。** 原始谱峰顶与默认输出逐一重合，20 个峰都向低角度偏移。独立双线拟合仍为 5/20。详见[铜靶排查与逐峰对照](validation/Cu-LaB6.md)和[五组实验的比较方法](validation/README.md)。

**铜靶 LaB₆ 与 Si 交叉验证。** 牛津大学与 NIST 共 45 份扫描，另有 2 份补充对照，其中 APS-La 就是上文的铜靶 LaB₆，另一份 D500 谱按铜靶假设比较，原文件未确认靶材。与 4 份同步辐射扫描合计 51 份独立文件。47 份谱的 827 条目标线中，803 条双向唯一配对，739 条绝对偏差小于 0.05°。多组发布谱已有同向偏差，方向随扫描而异。重复测量集中于 NIST，无法据此推断发生率或认定偏移主因。在仓库根目录运行 `python reproduce.py` 即可[复算全部 47 份扫描](validation/copper/README.md)。

![47 份谱相对铜靶参考角的平均偏差与牛津单色仪逐峰对照](validation/copper/overview.png)

## 快速开始

使用 Python 3.11+ 和 NumPy、SciPy、Matplotlib。

~~~powershell
git clone https://github.com/raincury1223-ui/xrd-peak-analyzer.git
cd xrd-peak-analyzer
python -m pip install -r requirements.txt
python xrd.py examples/synthetic.xy --out out/
~~~

也可通过 [pyproject.toml](pyproject.toml) 安装命令行入口：

~~~powershell
python -m pip install -e .
xrd-analyzer examples/synthetic.xy --reference examples/reference.csv --export-profile --out out/with-ref/
~~~

## 输入、参数与输出说明

- 支持 `.xy`、`.txt`、`.csv` 两列文本（空格、制表符、逗号或分号分隔；支持 UTF-8、UTF-16 BOM、GB18030、CP1252；二进制 `.raw` 需先导出文本）。
- 详细参数表、SNIP 背景扣除、自适应最小峰间距、分段扫描断点保护、参考峰双向唯一诊断及合成谱验收表见英文主文档 [README.md](README.md)。
- 每次推送和拉取请求都会触发 [GitHub Actions](.github/workflows/tests.yml)。Windows 和 Ubuntu 使用 Python 3.11 运行全部 31 项测试和示例命令，覆盖旧脚本的六字段解包及发布中途失败后的文件恢复。
- Ubuntu 另行运行 Ruff、检查所有受 Git 跟踪的 Python 文件合计不超过 600 行、验证可编辑安装后的命令行入口，并缓存 9 份原始文件。每次都会复核 SHA-256，复算 47 份扫描和 827 条逐峰记录，再篡改基准表末行验证失败时保留旧输出。开发环境可用 `python -m pip install ruff` 安装检查工具。
- [五组实验谱和辅助拟合](validation/README.md#local-reproduction)单独复核。`reproduce.py` 不执行伪 Voigt 拟合。

## 许可证

本项目采用 [MIT 许可证](LICENSE)。Copyright (c) 2026 raincury1223-ui.
