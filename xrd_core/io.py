"""读取仪器文本。表头可以跳过，数据段中的坏行必须报告。"""
import csv, re
from pathlib import Path
import numpy as np
def decode(path):
    raw = path.read_bytes()
    if not raw.strip(): raise ValueError(f"{path.name} 为空文件")
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")): return raw.decode("utf-16")
    if b"\0" in raw: raise ValueError("检测到二进制内容，请导出两列文本")
    for encoding in ("utf-8-sig", "gb18030", "cp1252"):
        try: return raw.decode(encoding)
        except UnicodeDecodeError: pass
    raise ValueError("无法解码文本，请另存为 UTF-8")
def fields(line):
    if ";" not in line and ("\t" in line or re.fullmatch(r"\d+,\d+\s+[-+]?\d+(,\d+)?", line)):
        return [s.strip('"').replace(",", ".") for s in line.split()]
    if ";" not in line and "," not in line: return line.split()
    sep = ";" if ";" in line else ","
    row = next(csv.reader([line], delimiter=sep, skipinitialspace=True))
    return row if sep == "," else [s.replace(",", ".") for s in row]
def read_rows(path, reference=False):
    path = Path(path)
    if path.suffix.lower() not in (".xy", ".txt", ".csv"): raise ValueError("仅支持 .xy / .txt / .csv 文本，不能读取 .raw")
    rows, semicolon = [], False
    for line_no, line in enumerate(decode(path).splitlines(), 1):
        line = line.split("#", 1)[0].strip()
        if not line or line.startswith(("!", "//", "%")): continue
        parts = fields(line)
        if ";" in line and not parts[0].strip():
            if not semicolon or len(parts) < 2: continue
            try: float(parts[1])
            except ValueError: continue
            raise ValueError(f"{path.name} 第 {line_no} 行缺少 2θ 角度")
        semicolon = ";" in line
        if reference and "two_theta_deg" in parts and (parts[0]!="two_theta_deg" or parts.count("two_theta_deg")!=1):
            raise ValueError(f"{path.name} 第 {line_no} 行角度列必须唯一且位于首列")
        if not rows and re.match(r"2\s*(theta|θ|th\b)", line, re.I): continue
        try: angle = float(parts[0])
        except ValueError:
            if not rows: continue
            raise ValueError(f"{path.name} 第 {line_no} 行的 2θ 无效") from None
        try:
            value = 0 if reference else float(parts[1]) if len(parts)==2 else np.nan
            if not (0 <= angle <= 180 and np.isfinite(value)): raise ValueError
        except ValueError:
            raise ValueError(f"{path.name} 第 {line_no} 行错误，请检查列数、角度和强度") from None
        rows.append((angle, value))
    if not rows: raise ValueError(f"{path.name} 未找到数值数据，请检查表头与分隔符")
    return np.array(rows).T
def read_reference(path): return np.unique(read_rows(path, True)[0])
def read_scan(path):
    x, y = read_rows(path)
    if len(x) < 3: raise ValueError("扫描至少需要 3 个数据点")
    if np.all(np.diff(x) < 0): return x[::-1], y[::-1]
    if np.any(np.diff(x) <= 0): raise ValueError("2θ 必须严格单调，不能重复或乱序")
    return x, y
