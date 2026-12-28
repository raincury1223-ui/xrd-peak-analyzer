# 铜靶 LaB₆ 与 Si 的跨来源复测

**在多份扫描中，偏差已出现在发布的强度谱中，方向可正可负。** 47 份扫描中有 5 份的平均偏差绝对值达到 0.05°。其中 40 份来自 NIST，两组各 20 份，不能用 5/47 推算实验室中偏移的发生率。全部分析保留发布方角度，不平移、重采样或按参考线校准。

![每份扫描的平均偏差与牛津两台单色仪的逐峰偏差](overview.png)

[9 个源文件及 SHA-256](sources.csv) · [逐谱结果](summary.csv) · [逐峰结果](peaks.csv) · [原铜靶单谱排查](../Cu-LaB6.md)

## 表头和字段校验

[fields.json](fields.json) 分别定义两张结果表、数据源清单和三张参考峰表的字段。复算脚本在下载或读取实验数据前检查这六张表的首行，要求列名、单位后缀、顺序和列数完全一致。空文件、缺列、重复列、额外列或改名都会导致脚本退出，并显示出错文件和预期表头。

清单应含 9 个不同的扫描标识、缓存名和 SHA-256 值。脚本核对下载链接中的文件名、缓存文件类型和参考表名。三张固定参考表均按 `two_theta_deg,hkl` 排列，角度必须有限、严格递增且位于 0° 与 180° 之间。脚本用 CLI 解析器读回角度并与逐行记录对照。上述固定格式只适用于仓库内的复算数据。

生成结果表时，脚本从字段定义写出表头，逐行检查字段数量，再与基准表全文对照。仅在有意修改输出格式时才应同步更新字段定义、输出逻辑和基准表。

## 从空目录复现

每次推送及拉取请求时，[Ubuntu 任务](../../.github/workflows/tests.yml)都会运行下方的复算脚本。缓存键包含 `sources.csv` 的内容哈希，仅保存 9 个源文件。首次运行、清单变化或缓存被清理后需联网取数。缓存命中仍会逐个核对 SHA-256，重新生成两列谱和结果表。缓存不包含转换后的谱、参考表或分析结果。若基准不符，任务失败，日志会显示首张不一致表的前 100 行差异。

在 Windows PowerShell 运行。使用 Python 3.11 和项目依赖。已有环境可以跳过安装步骤。

~~~powershell
git clone https://github.com/raincury1223-ui/xrd-peak-analyzer.git
cd xrd-peak-analyzer
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python reproduce.py
~~~

[复算脚本](../../reproduce.py)首次运行按清单下载 9 个文件。每个文件先核对 SHA-256，校验通过才保存到 `out/cross/`。也可按 `local_name` 手动放入原始字节。缓存齐全后可离线复算，日常 `xrd.py` 始终离线。网络失败可重试，校验失败请检查对应缓存文件，移走损坏的副本再运行。文件名和解析规则只适用于清单中的固定数据。

脚本先在缓存目录下的临时目录写出 47 份两列谱，以 17 位有效数字保存，逐份通过 CLI 的读取函数核对所有角度和强度，按读回数据分析。两张结果表均通过后，才向 `out/cross/` 发布 47 个 `<scan>.xy`、`summary.csv` 和 `peaks.csv`，逐行比对仓库中的两张表，包含行数、状态和按六位小数记录的数值。缺峰、输入异常或基准不符时返回非零状态，原有输出保持不变。若替换过程中遇到文件占用等异常，脚本会尝试回滚已替换的文件。请勿并发写入同一目录或在复算结束前读取结果。

正常结束显示 `summary.csv 47 OK` 和 `peaks.csv 827 OK`。若依赖版本变化带来舍入差异，先比较两张表再判断原因。汇总图为静态插图，脚本复算图中数据。

单谱示例使用仓库内的参考峰表。运行上面的复算命令后即可执行。

~~~powershell
python xrd.py out/cross/XP-La.xy --wavelength 1.5405929 --reference validation/copper/La-ref.csv --out out/xp-la
python xrd.py out/cross/EMP-Si.xy --wavelength 1.5405929 --reference validation/copper/Si-ref.csv --out out/emp-si
python xrd.py out/cross/CU-D500-La.xy --wavelength 1.5405929 --reference validation/copper/La-660b-ref.csv --out out/d500
~~~

## 样品和证据范围

| 来源 | 份数 | 光学与装样信息 |
|---|---:|---|
| [牛津大学 IMC](https://imc.site.ox.ac.uk/x-ray/learning-centre) | 5 | [D8](https://imc.site.ox.ac.uk/x-ray/instruments/bruker-d8-advance-eco) 测玻璃载片上的 LaB₆。[X’Pert](https://imc.site.ox.ac.uk/x-ray/instruments/malvern-panalytical-xpert) 与 [Empyrean](https://imc.site.ox.ac.uk/x-ray/instruments/malvern-panalytical-empyrean-alpha-1) 各测硅片旋转台上的 LaB₆ 和玻璃载片平板支架上的 Si |
| [NIST 660c](https://data.nist.gov/od/id/mds2-2315) | 20 | Cu，后置石墨分析器，分段扫描。保留采集区间之间的空隙，不插值 |
| [NIST 640f](https://data.nist.gov/od/id/mds2-2251) | 20 | Cu，前置 Ge(111) 单色器，连续扫描 |
| [GSAS-II 宽角教程](https://advancedphotonsource.github.io/GSAS-II-tutorials/CWInstDemo/FindProfParamCW.html) | 1 | `APS-La` 是历史标识。教程指定铜靶，未确认测量单位和标样批次，借用 660c 比较 |
| [xrayutilities 示例](https://github.com/dkriegner/xrayutilities/blob/deff08fbe98d5995513757b7a6d57cffe21b9a3f/examples/simpack_powdermodel.py) | 1 | 保留历史标识 `CU-D500-La`。D500 来自文件名。实验室、靶材、批次及与[相关论文](https://journals.iucr.org/j/issues/2015/02/00/po5035/index.html)的对应关系未确认，仅按 Cu 和 660b 假设复算 |

主分析覆盖有明确机构和标样记录的牛津与 NIST 共 45 份扫描。其余两份用于保留既有比较，不据此增加独立实验室数。排除头部注明 Co 的 UXD 文件和缺少实验记录的 oneXRD 测试文件。

GSAS STD 从 BANK 起点与步长恢复角度，强度取每格末六位。D500 取解压后的前两列。NIST CIF 仅用 `*_meas` 块的 `_pd_proc_2theta_corrected` 和 `_pd_proc_intensity_total` 进行寻峰。该角度是发布方处理后的坐标，不能视为未经任何处理的测角仪原始读数。`*_calc` 只用于 `nist_calc_max_deg` 对照，属于同源拟合结果。

## 参考角与计数

对于立方晶胞，参考角为 $2\arcsin(\lambda\sqrt{h^2+k^2+l^2}/(2a))$，换算至度。统一取 Cu Kα₁ 波长 1.5405929 Å。表中第一列供 CLI 读取，第二列为代表性反射。未按温度或装样情况调整。

| 参考表 | 晶格常数 Å | 依据 |
|---|---:|---|
| [La-ref.csv](La-ref.csv) | 4.156826 | [NIST 660c 表 1](https://tsapps.nist.gov/srmext/certificates/660c.pdf#page=4) |
| [Si-ref.csv](Si-ref.csv) | 5.431144 | [NIST 640f 表 1](https://tsapps.nist.gov/srmext/certificates/archives/640f.pdf#page=3) |
| [La-660b-ref.csv](La-660b-ref.csv) | 4.15689 | 延用原验证的 [660b 比较值](https://www.nist.gov/system/files/documents/mml/1-0_RVonDreele_APD_IV.pdf#page=2)，只用于 D500 示例 |

先用默认设置独立寻峰。复测时在每条参考线左右各 0.6° 内，比较最高净峰与发布强度最大点，后者并列时取第一个点。这个宽窗口只供核查。CLI 的唯一配对仍要求 ±0.10° 内双向唯一，复算表与 CLI 均将角差舍入至小数点后 12 位再判定，严格匹配要求绝对偏差小于 0.05°，恰好等于 0.05° 时不计入。全线均值包含未配对的位置，`params.json` 的均值只统计唯一配对。

| 扫描 | 目标线 | 唯一配对 | 严格匹配 | 单谱平均偏差（°） |
|---|---:|---:|---:|---:|
| 牛津 D8-La | 13 | 13 | 0 | +0.06991 |
| 牛津 XP-La | 24 | 15 | 7 | −0.07785 |
| 牛津 EMP-La | 24 | 9 | 2 | −0.11687 |
| 牛津 XP-Si | 11 | 11 | 10 | +0.03096 |
| 牛津 EMP-Si | 11 | 11 | 11 | −0.00452 |
| NIST 660c | 480 | 480 | 460 | +0.00856 至 +0.05273 |
| NIST 640f | 220 | 220 | 220 | −0.02160 至 −0.00742 |
| **主分析** | **783** | **759** | **710** | |
| GSAS-II 教程 | 20 | 20 | 5 | −0.05784 |
| D500 示例 | 24 | 24 | 24 | +0.00514 |
| **全部** | **827** | **803** | **739** | |

### 如何解释偏差

- 牛津两台单色仪上，同为 LaB₆ 时角度趋势相近，换成 Si 后明显改变。但样品材料和支架同时变化，不能单独识别装样高度效应。汇总表用 $c+B\cos\theta$ 描述趋势，并列出常量、余弦、常量加余弦、常量加正切四个模型的逐线留一预测 RMSE。拟合系数不用于校准。
- NIST 两组扫描的平均偏差与 CIF 记录的垂直位移参数相关，660c 的 Pearson $r=-0.9986$，640f 为 $-0.9153$。参数来自同谱精修，缺少独立机械读数。偏差与[位移及零点模型](https://journals.iucr.org/j/issues/1999/01/00/gl0561/index.html)相容，无法认定主因。640f 的 220 条线均在 0.05° 内，其中 `N640-20181018_115623` 平均偏差为 −0.02160°，超过 0.02°。
- 827 个窗口内都有候选，825 个与首个最高点相同。`N660-500b` 和 `N660-700a` 的首峰各有相邻两点并列最高，扣背景后选中后一采样点，差 0.01°。改变 SNIP 半窗至 0、20、80 点，相对默认 40 点共有 5 条线位置变化，最大差 0.015°。13 条 660c 的 (110) 反射标为 `overlap`，不报告宽度和尺寸。这些结果仅验证指定主峰定位，不能证明所有检出峰都真实或尺寸准确。
- XP-La 和 EMP-La 分别有 9 条、15 条参考线超出 ±0.10°，在 ±0.30° 内仍有检出峰。警告提示复核，不能据此判定物理归属或估计误报率。D500 示例在 18° 以下有 25 个额外检出峰，低角背景波动明显。可用 `--range 18 150` 对照，不把额外峰一律判为噪声。
