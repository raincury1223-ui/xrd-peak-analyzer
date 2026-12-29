# XRD Peak Analyzer · 本地衍射谱分析

[![Tests](https://github.com/raincury1223-ui/xrd-peak-analyzer/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/raincury1223-ui/xrd-peak-analyzer/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

读取仪器导出的两列 $2\theta$–强度文本，扣除背景，标注衍射峰并计算晶面间距、半高全宽和 Scherrer 相干衍射畴尺寸。所有运算在本地完成。工具只处理 XRD，不调用 AI、在线数据库或图形界面。

![模拟谱中的三个衍射峰。上图为净强度与参考位置，下图为原始信号和 SNIP 背景。](examples/annotated.png)

上图的橙色圆点表示保留的峰，紫色短线表示外部参考位置。下图可检查背景是否切入宽峰。两图的纵轴沿用输入强度单位，各自按数据范围定标。

## 真实实验谱验证

用美国先进光子源（APS）公开的 GSAS-II 教程数据复测 5 组扫描。固定 0.3° 间距会漏掉部分窄而相邻的衍射峰。新版沿用原有的峰高和突出度筛选，默认根据强峰宽度估计最小间距。以绝对角度偏差小于 0.05° 为标准，79 个指定参考位置中，匹配数从 52 增至 64。该计数不衡量所有检出峰的准确率。

![Jadarite 近邻峰与五组实验谱的峰位偏差](validation/comparison.png)

**铜靶 LaB₆ 的 20 个主峰都已检出，只有 5 个落在 0.05° 内。** 原始谱峰顶与默认输出逐一重合，20 个峰都向低角度偏移。独立双线拟合仍为 5/20。详见[铜靶排查与逐峰对照](validation/Cu-LaB6.md)和[五组实验的比较方法](validation/README.md)。上面的历史统计按最近峰计数，下面的参考诊断还会排除配对歧义。

**铜靶 LaB₆ 与 Si 交叉验证。** 牛津大学与 NIST 共 45 份扫描，另有 2 份补充对照。47 份谱的 827 条目标线中，803 条双向唯一配对，739 条绝对偏差小于 0.05°。多组发布谱已有同向偏差，方向随扫描而异。重复测量集中于 NIST，无法据此推断发生率或认定偏移主因。

在仓库根目录运行 `python reproduce.py` 即可[复算全部 47 份扫描](validation/copper/README.md)。仅复算脚本首次取数需要联网，已有完整缓存时可离线运行。脚本校验 9 个源文件，按 CLI 的读取方式逐点核对导出的 47 份两列谱，再用读回的数据计算并逐行对照两张基准表。

![逐谱平均偏差与牛津两台仪器的逐峰对照](validation/copper/overview.png)

## 从示例开始

使用 Python 3.11 和 NumPy、SciPy、Matplotlib。以下命令适用于已安装 Python 3.11 和 Git 的 Windows PowerShell。

~~~powershell
git clone https://github.com/raincury1223-ui/xrd-peak-analyzer.git
cd xrd-peak-analyzer
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe xrd.py examples/synthetic.xy --out out/
~~~

若当前环境已有 Python 3.11 和上述依赖，在项目根目录直接执行以下命令。第二条会叠加参考峰位，同时导出逐点数据。

~~~powershell
python xrd.py examples/synthetic.xy --out out/
python xrd.py examples/synthetic.xy --reference examples/reference.csv --export-profile --out out/with-ref/
~~~

换成实际数据时，把 `input.xy` 替换成文件路径。含空格的路径用引号包住。可选参数示例如下。

~~~powershell
python xrd.py input.xy --out out/
python xrd.py input.xy --range 15 75 --smooth 9 --snip 40 --height 20 --prominence 15 --distance 0.3 --wavelength 1.5406 --k 0.9 --out out/trial/
python xrd.py --help
~~~

## 输入文件

- 支持 `.xy`、`.txt`、`.csv`。按列读取角度（度）和强度，分隔符可以是空格、制表符、逗号或分号。小数点建议使用 `.`。小数逗号可配合分号或制表符。支持 UTF-8、带 BOM 的 UTF-16、GB18030 等常见编码。
- 跳过开头的文字表头、空行以及以 `#`、`!`、`%`、`//`、`;` 开始的注释。数据段出现坏行会报出行号。至少需要 3 个数值点，角度在 0° 至 180° 之间且严格单调。降序谱自动反转，重复或乱序角度会报错。
- 识别到分号分隔的表头或数据后，若角度列为空且第二列是数值（如 `;500`），程序会报告缺少角度及原文件行号。分号开头的文字注释仍可使用。纯数字注释请用 `#` 开头。
- 对于二进制 `.raw`，请先用仪器软件导出两列文本。若文件含多次扫描或额外列，先选取单次扫描的角度列和强度列。
- `--reference` 读取参考 CSV **第一列**的 $2\theta$，其他列仅作备注。参考位置需与实测谱对应同一波长，只有分析范围内的角度会绘制。参考线不影响寻峰，也不构成物相鉴定。[参考表格式](examples/reference.csv)

## 参数和调节顺序

| 选项 | 默认值 | 含义 |
|---|---|---|
| `--out` | `out` | 输出目录。再次使用同一目录会覆盖本次写入的同名文件 |
| `--reference FILE` | 无 | 叠加参考角度并输出逐峰偏差，第一列单位为度，不校准谱线 |
| `--export-profile` | 关闭 | 额外导出 `profile.csv`，便于在 Excel 或 Origin 复核背景 |
| `--range LOW HIGH` | 全谱 | 闭区间，单位为度。先在原谱平滑和估背景，再截取分析区间 |
| `--smooth N` | 0 | 二阶 Savitzky–Golay 平滑，0 关闭，单独写 `--smooth` 用 9 点，手动窗口为至少 5 的奇数 |
| `--snip N` | 40 | SNIP 最大半窗，单位为采样点，0 关闭。短扫描自动缩至可用范围 |
| `--height H` | 自动 | 最低净峰高，单位同原始强度 |
| `--prominence P` | 自动 | 峰相对周边谷底的最低突出度，单位同原始强度 |
| `--distance D` | 自动 | 最小峰间距，单位为度。冲突时优先保留较高的峰。用 `--distance 0.3` 恢复旧版间距 |
| `--wavelength L` | 1.5406 | 波长，Å，默认 Cu Kα₁ |
| `--k K` | 0.9 | Scherrer 形状因子 |

1. **先看下图背景。** SNIP 在线性强度上从最大半窗递减至 1，每一轮在当前位置强度与两侧等距强度的均值之间取较小值。若背景随宽峰明显抬升，尝试增大 `--snip`。已扣背景的数据可用 `--snip 0`。
2. **再看弱峰与噪声。** 高度和突出度未指定时，取分析区间净强度最大值的 1% 与估计噪声的 8 倍中较大者，并加浮点误差下限。噪声用整条原始扫描强度一阶差分的 MAD 除以 $0.67449\sqrt{2}$ 估计，避免窄范围内的峰形主导噪声估计。原始扫描少于 15 点时只用相对阈值与浮点下限。漏检时可分别调低高度和突出度。该规则是经验起点，不能保证排除所有噪声峰。
3. **检查近邻峰。** 自动模式从已过阈值的候选峰中取突出度至少为区间最大净强度 10% 的强峰。用其半突出度宽度中位数的 4 倍和角度步长中位数的 5 倍中较大者，再以 0.3° 为上限。没有合适强峰时采用 0.3°。这是经验规则，可能保留更多噪声峰或双线。批量比较时可统一指定固定间距，实际值见 `effective.distance`。
4. **最后复核峰宽。** 自动间距用的宽度只参与筛选，报告的 FWHM 仍取净峰高的一半。平滑可能改变峰宽，建议先关闭平滑再比较。平滑和 SNIP 按点数计算，步长明显不均时需额外检查。最小间距和半高交点始终按实际角度计算。

## 读结果

- [peaks.csv](examples/peaks.csv) 为带 UTF-8 BOM 的峰表，按角度递增排序，可用 Excel 打开。`intensity` 是处理后峰高，`relative_pct` 以本次保留的最高峰为 100%，不计算积分面积。
- [annotated.png](examples/annotated.png) 为 300 dpi、3000 × 1950 像素。峰多时优先标注高峰角度，全部峰均有圆点和 CSV 记录。
- [params.json](examples/params.json) 保存输入及参考文件的路径和 SHA-256、指定参数、实际窗口和阈值、软件版本、算法约定及警告。`null` 表示未手动提供，自动值见 `effective`。
- 可选的 `profile.csv` 按角度升序输出分析区间内的 2θ、原始强度、背景及净强度。开启平滑后，净强度等于平滑强度减去背景。关闭 SNIP 时背景列为零。

### 参考峰诊断

传入 `--reference` 时，查看 `params.json` 的 `reference_check.rows`。在扫描范围内对参考角去重，列出每条线 ±0.10° 内的保留峰。这个窗口用于找候选，判定匹配仍要求**绝对偏差严格小于 0.05°**。两个窗口都只是项目的核查约定。

| 状态 | 如何解读 |
|---|---|
| `match` / `outside` | 双向唯一配对，分别表示达到或未达到匹配标准。`delta_deg` 为实测减参考 |
| `ambiguous` | 存在多个候选峰，或同一峰位于多个参考窗口中。保留候选列表，偏差留空 |
| `missing` | 窗口内没有保留峰。可回看原谱，核对角度范围和寻峰参数 |

`paired` 和 `mean_delta_deg` 统计所有唯一配对，包括 `outside`。`matched` 只计 `match`。至少 5 个唯一配对全部同向且平均偏差绝对值达到 0.05° 时，命令行提示复核。若参考线在 ±0.10° 内没有候选且 ±0.30° 内存在检出峰，同样会发出大偏移警告。密集谱中有些峰即使肉眼可分，也可能配对不唯一。该检查不能确定峰的物理归属，不会改变峰表、晶面间距或尺寸。

### 峰宽与尺寸

`two_theta_deg` 是实测采样点的局部最大值位置。`fwhm_deg` 取净峰高一半处左右交点的角度差，交点由相邻样本线性插值。该定义与按峰突出度一半计算的宽度不同。`status` 为 `ok` 时输出峰宽和尺寸。若缺少半高交点（`incomplete`），或半高区间内有多个通过高度和突出度筛选的候选峰（`overlap`），峰宽、β 和 D 留空。没有分辨出独立峰顶的肩峰仍可能影响读数。

**分段扫描。** 若相邻两点的角度间隔超过其左右相邻步长中较大值的 5 倍（在端点只看可用一侧），程序将此处视为采样断点。用原谱判断断点，再按指定范围裁剪。若半高交点需要跨断点寻找，保留峰位，标记为 `incomplete`，留空 FWHM、β 和 D。自动间距也排除跨断点的半突出度宽度。5 倍是识别孤立大间隙的经验阈值。连续缺测或变步长扫描仍需人工复核，平滑与背景扣除仍按采样点顺序进行。

**扫描边界需特别复核。** SNIP 会使原谱两个端点的净强度归零。若峰顶距原始扫描端点不足一个初测 FWHM，程序保守地标为 `edge`，同样留空峰宽、β 和 D。此时连峰位也可能偏移，建议扩大实际扫描范围。此规则用于提示风险，不能识别所有截断峰。

令 $\theta$ 为实测峰位的一半。按一级 Bragg 衍射和 Scherrer 公式计算

$$
d=\frac{\lambda}{2\sin\theta},\qquad
\beta=\mathrm{FWHM}_{2\theta}\frac{\pi}{180},\qquad
D_{\mathrm{nm}}=\frac{K\lambda_{\mathrm{\mathring A}}}{10\beta\cos\theta}.
$$

`d_A` 的单位为 Å，`beta_rad` 已从度转换为弧度。**`D_nm` 未做仪器展宽校正，也未分离微应变展宽。** 它是表观相干衍射畴尺寸，不能直接当作显微组织的晶粒尺寸。此工具不做重叠峰拟合或 Rietveld 精修。

## 合成谱验收

[测试谱](examples/synthetic.xy) 的步长为 0.02°，包含三个高斯峰、弯曲背景及种子为 42 的高斯噪声。参考峰只用于画图和事后对照。以下结果来自合成谱的默认参数运行。

| 真值 2θ | 检出 2θ | 峰位绝对误差 | 真值 FWHM | 实测 FWHM | 宽度相对误差 |
|---:|---:|---:|---:|---:|---:|
| 24.37° | 24.36° | 0.01° | 0.320° | 0.32233° | 0.73% |
| 43.18° | 43.20° | 0.02° | 0.500° | 0.50106° | 0.21% |
| 65.23° | 65.26° | 0.03° | 0.700° | 0.70327° | 0.47% |

公式核对采用 $2\theta=60^\circ$、FWHM 为 0.2°、波长 1.5406 Å、$K=0.9$，得到 $d=1.5406$ Å、$\beta=\pi/900$ rad、$D\approx45.866374$ nm。

~~~powershell
python examples/generate.py
python xrd.py examples/synthetic.xy --reference examples/reference.csv --out examples/
python -m unittest -v
~~~

前两条重建示例，最后一条独立运行测试。空文件、坏行、无峰或参数错误会返回非零退出码，终端给出错误原因。若输出目录保留了之前成功运行的文件，以本次命令退出状态为准。

每次推送及拉取请求都会触发 [GitHub Actions](.github/workflows/tests.yml)。Windows 和 Ubuntu 均用 Python 3.11 运行全部单元测试和示例命令。少于 29 项测试或任一测试失败都会使任务失败。测试会读取实际导出的 `peaks.csv`，在默认及自定义波长、K 值下独立核算晶面间距、相对强度、弧度峰宽和 Scherrer 尺寸。

Ubuntu 还检查 Python 总行数不超过 600，并重新计算 47 份实验谱，逐行核对 47 条汇总和 827 条峰记录。任一差异都会使工作流失败。另在隔离副本中故意修改最后一条峰记录，确认复算拒绝差异并保留上一批输出。

## 许可证

本项目采用 [MIT 许可证](LICENSE)。Copyright (c) 2026 raincury1223-ui.
