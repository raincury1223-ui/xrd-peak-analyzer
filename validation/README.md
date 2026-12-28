# 五组实验粉末 XRD 扫描的复测

后续[铜靶 LaB₆ 排查](Cu-LaB6.md)复测了这五份扫描，峰表均与本页自动间距版逐字节一致。本页保留历史最近峰统计。新版 `--reference` 另行检查双向唯一性，适合筛出需要人工复核的重叠窗口。

旧版在所有光谱上使用 0.3° 的固定最小峰间距。Jadarite 的两条强峰相距仅 0.068°，原始数据已经分开，软件却抑制了较低的一条。新版按强峰宽度调整间距，识别出 7.446° 与 7.514° 两个峰。两者的直接半高全宽分别约为 0.00826° 和 0.00801°。

![左侧为 Jadarite 实测净谱局部，右侧为各组实测峰位减参考峰位](comparison.png)

[原始数据清单和 SHA-256](sources.csv) · [五组汇总](summary.csv) · [79 条逐峰对照](matches.csv) · [24 条峰宽对照](widths.csv)

## 新旧结果

新旧版均用同一份扫描、全角度范围、原始采样点、关闭平滑、SNIP 半窗 40 点、自动高度与突出度。旧版使用 [bbe15b4](https://github.com/raincury1223-ui/xrd-peak-analyzer/commit/bbe15b4)，新版用自动间距。指定相应波长，不对角度加偏移。对每个参考位置取最近的检出峰，只有 $|2\theta_{\rm obs}-2\theta_{\rm ref}|<0.05^\circ$ 才计入。已逐组检查，窗口内没有重复使用同一检出峰。

| 扫描 | 点数 | 波长 Å | 自动间距 ° | 全谱检出数，旧 → 新 | 参考位置匹配，旧 → 新 | 新版平均绝对偏差 ° |
|---|---:|---:|---:|---:|---:|---:|
| 3844 · LaB₆ SRM 660a | 132992 | 0.413128 | 0.02346 | 39 → 39 | 24/24 → 24/24 | 0.00034 |
| 6231 · Jadarite | 49497 | 0.413529 | 0.03421 | 43 → 130 | 5/7 → 7/7 | 0.00925 |
| 8714 · 蔗糖粉 | 49493 | 0.413259 | 0.02059 | 41 → 130 | 9/14 → 14/14 | 0.03212 |
| 8716 · 研磨蔗糖 | 49494 | 0.413259 | 0.02225 | 39 → 113 | 9/14 → 14/14 | 0.03227 |
| Cu · 实验室 LaB₆ | 8378 | 1.5405929 | 0.30000 | 26 → 26 | 5/20 → 5/20 | 0.05784 |

平均绝对偏差使用每个参考位置的最近峰，包含窗口外的峰。[逐峰表](matches.csv)中 `delta` 为实测角度减参考角度，`within_0.05` 为 0 表示超出窗口。右图同组点沿纵向轻微错开以避免遮盖。判定窗口沿用项目合成谱验收的 0.05°，不代表仪器不确定度。

**怎么解读 52/79 → 64/79。** 这是指定参考线的覆盖情况。参考表只列部分衍射线，也未给全部额外检出峰做标注，无法据此计算全谱精确率。自动间距是在查看这批扫描后设计的，上表属于开发验证。改用更严的 0.02° 窗口，新版只有 32/79 落入范围。实际应用应根据仪器分辨率、样品状态和波长选择容差。

## 实测来源和参考依据

原始文件来自 Advanced Photon Source 的 [GSAS-II 教程仓库，固定版本 a921820](https://github.com/AdvancedPhotonSource/GSAS-II-tutorials/tree/a9218206342c50ea89ae6442d4edc5760cad08b4)。前四组来自 [11-BM 寻峰教程](https://advancedphotonsource.github.io/GSAS-II-tutorials/FitPeaks/Fit%20Peaks.htm)及其[实验文件](https://advancedphotonsource.github.io/GSAS-II-tutorials/FitPeaks/data/)，使用各自文件头的平均或校准波长。最后一组来自 [CW 仪器参数教程](https://advancedphotonsource.github.io/GSAS-II-tutorials/CWInstDemo/FindProfParamCW.html)的宽角扫描部分。仓库仅保存派生结果、引用和校验值。原始文件由原发布方提供。

- **3844** 的样品头标明 SRM 660a。根据 [NIST 660a 证书](https://tsapps.nist.gov/srmext/certificates/archives/660a.pdf)的立方晶胞参数 4.1569162 Å 和表 1 的 24 组反射，按 $d=a/\sqrt{h^2+k^2+l^2}$ 算晶面间距，再按实测波长换算角度。最大绝对偏差 0.00108° 以内。评估仅覆盖上述反射，未用铜靶角度直接比较同步辐射谱。
- **6231** 文件头记录为 295 K。使用 [Handbook of Mineralogy 的 Jadarite 条目](https://www.handbookofmineralogy.org/pdfs/jadarite.pdf)所列全部 7 条粉末线的 d 值，经一级 Bragg 公式换算。参考线与局部极大值只按邻近关系配对，不能确定单个晶面的归属。10.580° 处的候选峰存在重叠，仍记峰位，宽度和尺寸留空。
- **8714、8716** 文件头均为 100 K，分别是直接使用的 Domino 10X 糖粉和在丙酮中研磨的蔗糖。取 [NBS Monograph 25，第 11 分册，第 66–67 页](https://www.govinfo.gov/content/pkg/GOVPUB-C13-77345a4ae8aaffbb4f8366c763a5de89/pdf/GOVPUB-C13-77345a4ae8aaffbb4f8366c763a5de89.pdf#page=72)蔗糖表中相对强度至少为 20 的 14 个 d 值。该表测量温度为 25 °C。两组对室温参考的偏差均向高角方向，不能全部归因于软件。两次扫描对应的 14 个峰之间最大差约 0.001°。全谱互为最近邻且相差不超过 0.003° 的峰对从 33 增至 110，说明不少新增峰可重复观察，但两组共同的系统误差也可能重复。
- **Cu** 使用 [NIST660CBI.gsas](https://advancedphotonsource.github.io/GSAS-II-tutorials/CWInstDemo/data/) 和教程指定的 Cu Kα 实验室条件。文件头没有明确给出批次和实测波长，故把 [NIST 660c 证书](https://tsapps.nist.gov/srmext/certificates/660c.pdf)的 4.156826 Å 及表 1 波长 1.5405929 Å 用作外部比较基准，取扫描范围内的 20 组反射。20/20 都在 0.10° 内，但只有 5/20 在 0.05° 内，偏差约 −0.075° 至 −0.034°。没有独立校准信息，不做自动平移。铜靶双线、样品位移、零点和峰形均需依靠实验条件进一步核查。

## 半高全宽交叉检查

对 3844 的上述 24 个峰，另用 SciPy `curve_fit` 在参考角左右各 0.06° 的**原始强度**上无权重拟合线性背景加伪 Voigt 单峰。令 $u=((x-c)/w)^2$，模型为

$$
I(x)=b+m(x-c)+H\left[(1-\eta)e^{-4\ln(2)u}+\frac{\eta}{1+4u}\right].
$$

初始中心为参考角，限制在 ±0.01°，初始 $w=0.009^\circ$，限制在 0.0005° 至 0.05°，初始混合系数 0.5，取值 0 至 1。峰高初值为窗口极差且非负，背景初值为窗口最小值，初始斜率为 0。工具直接测量的 FWHM 与拟合 $w$ 的绝对相对差中位数为 **0.34%**，最大 **1.37%**。这是两种测量方法的一致性检查，拟合宽度没有作为真值。未校正仪器展宽，结果不能验证 Scherrer 尺寸的绝对准确度。

## 在本地复测

按 [sources.csv](sources.csv) 的固定链接下载五份原始文件，保留原文件名放进 `out/real/`。请用原始字节下载，转换换行符会改变校验值。工具本身仍只接收两列文本。FXYE 使用 BANK 之后的角度和强度列，角度由百分之一度换成度，第三列不参与分析。GSAS STD 每格 8 字符，强度取后 6 字符，横坐标由 BANK 中的起点和步长还原。未插值、重采样或按参考峰校准。

在仓库根目录的 Python 3.11 环境执行以下片段，可转换为两列文本，并打印固定与自动间距的检出数和匹配数。已验证本版 `distance=0.3` 与旧版这五组扫描的检出角度一致。匹配只在寻峰结束后执行。

~~~python
from pathlib import Path
import csv, hashlib
import numpy as np
from xrd_core.processing import analyze

root = Path("out/real")
with open("validation/matches.csv", encoding="utf8") as f:
    refs = list(csv.DictReader(f))
with open("validation/sources.csv", encoding="utf8") as f:
    scans = list(csv.DictReader(f))
for s in scans:
    name = s["scan"]
    raw = (root / s["url"].split("/")[-1]).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == s["sha256"]
    lines = raw.decode("latin1").splitlines()
    i = next(i for i, t in enumerate(lines) if t.startswith("BANK"))
    bank, body = lines[i].split(), lines[i+1:]
    if name == "Cu":
        y = np.array([int(t[j+2:j+8]) for t in body for j in range(0,80,8) if t[j:j+8].strip()])
        x = (float(bank[5]) + np.arange(len(y))*float(bank[6])) / 100
    else:
        angle, y = np.loadtxt(body, usecols=(0, 1)).T
        x = angle / 100
    assert len(x) == int(s["points"]) == int(bank[2])
    np.savetxt(root / (name + ".xy"), np.c_[x,y], fmt="%.12g")
    reference = np.array([float(t["ref_2theta_deg"]) for t in refs if t["scan"] == name])
    for gap in (0.3, None):
        r = analyze(x, y, wavelength=float(s["wavelength_A"]), distance=gap)
        peaks = np.array([p["two_theta_deg"] for p in r.peaks])
        idx = abs(peaks[:,None] - reference).argmin(axis=0)
        ok = abs(peaks[idx] - reference) < 0.05
        assert len(set(idx[ok])) == ok.sum()
        print(name, r.effective["distance"], len(peaks), ok.sum(), "/", len(reference))
~~~

例如，转换后可从项目根目录运行以下命令，得到同一份 Jadarite 谱的两次分析结果。

~~~powershell
python xrd.py out/real/6231.xy --wavelength 0.413529 --distance 0.3 --out out/fixed
python xrd.py out/real/6231.xy --wavelength 0.413529 --out out/adaptive
~~~
