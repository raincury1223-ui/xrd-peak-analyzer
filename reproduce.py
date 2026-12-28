"""Rebuild the copper benchmark from verified public data. Run from the repository root."""
import csv, hashlib, io, re, urllib.request, zipfile
from pathlib import Path
import numpy as np
from xrd_core.io import read_scan
from xrd_core.processing import analyze, compare_reference

DATA, OUT = Path("validation/copper"), Path("out/cross")
def rows(path):
    return list(csv.DictReader(path.read_text("utf8").splitlines()))

def scans(src):
    path = OUT / src["local_name"]
    if path.exists(): data = path.read_bytes()
    else:
        print("Downloading", path.name, flush=True)
        with urllib.request.urlopen(src["url"], timeout=90) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != src["sha256"]: raise ValueError(f"SHA-256 mismatch: {path}")
    if not path.exists(): path.write_bytes(data)
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as z:
            for n in sorted(v for v in z.namelist() if v.endswith(".cif") and "/" not in v):
                text = z.read(n).decode("latin1")
                parts = re.split(r"(?m)^data_pd_proc_.*_(meas|calc)\s*$", text)
                if parts[1::2] != ["meas","calc"]: raise ValueError(n)
                meas, calc = [np.loadtxt(io.StringIO(p.split("_pd_proc_ls_weight")[1]), usecols=(0,1)).T for p in parts[2::2]]
                tag = n.split("_")[-1][:-4] if src["scan"] == "N660" else n[8:23]
                yield src["scan"]+"-"+tag, *meas, calc, text.split("_pd_spec_vertical_displacement_mm")[1].split()[0]
        return
    if path.suffix == ".gsas":
        _, bank, *body = path.read_text("ascii").splitlines()
        y = np.array([int(t[j+2:j+8]) for t in body for j in range(0,80,8) if t[j:j+8].strip()])
        x = (float(bank.split()[5]) + np.arange(len(y))*float(bank.split()[6])) / 100
    else:
        x,y = np.loadtxt(path, usecols=(0,1)).T if path.suffix == ".bz2" else read_scan(path)
    yield src["scan"], x, y, None, None

def maxima(x,y,t):
    mask = abs(x-t) <= .6
    return x[mask][np.argmax(y[mask])]

def measure(src, name, x, y, calc, disp):
    refs = [r for r in rows(DATA/src["reference"]) if x[0] <= float(r["two_theta_deg"]) <= x[-1]]
    angles = np.array([float(r["two_theta_deg"]) for r in refs])
    np.savetxt(OUT/(name+".xy"), np.c_[x,y], fmt="%.15g")
    result, *others = [analyze(x,y,wavelength=1.5405929,snip=k) for k in (40,0,20,80)]
    pos = np.array([p["two_theta_deg"] for p in result.peaks])
    check = compare_reference(pos,angles)
    def main(run,t):
        return max((p for p in run.peaks if abs(p["two_theta_deg"]-t)<=.6),key=lambda p:p["intensity"])
    delta, raw = [], []
    for t,ref,row in zip(angles,refs,check["rows"]):
        peak = main(result,t)
        obs = peak["two_theta_deg"]
        raw.append(maxima(x,y,t))
        delta.append(obs-t)
        sensitivity = max(abs(main(r,t)["two_theta_deg"]-obs) for r in others)
        peaks.append([name,src["lab"],src["sample"],ref["hkl"],t,raw[-1],obs,obs-t,peak["fwhm_deg"],peak["status"],
                      int(abs(obs-t)<.05),row["status"],sensitivity,maxima(*calc,t) if calc is not None else None])
    d = np.array(delta)
    same, near = check["offset_warning"], check["near_miss"]
    theta = np.radians(angles/2)
    one,c = np.ones_like(d),np.cos(theta)
    def loo(*columns):
        a = np.column_stack(columns)
        h = a @ np.linalg.pinv(a)
        return np.sqrt(np.mean(((d-h@d)/(1-h.diagonal()))**2))
    summary.append([name,*(src[k] for k in ("lab","instrument","sample","mount","optics")),len(x),np.median(np.diff(x)),
                    result.effective["distance"],len(pos),len(d),sum(abs(angles+d-raw)<1e-10),sum(abs(d)<.05),
                    check["paired"],check["matched"],*(sum(r["status"]==s for r in check["rows"]) for s in ("ambiguous","missing")),
                    near,int(same),int(same or near>0),d.mean(),d.min(),d.max(),*np.polynomial.polynomial.polyfit(c,d,1),
                    loo(one),loo(c),loo(one,c),loo(one,np.tan(theta)),float(disp) if disp else None])

if __name__ == "__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    summary, peaks = [], []
    for src in rows(DATA/"sources.csv"):
        for scan in scans(src):
            measure(src,*scan)
    for filename,records,count in [("summary.csv",summary,47),("peaks.csv",peaks,827)]:
        baseline = (DATA/filename).read_text("utf8").splitlines()
        with (OUT/filename).open("w",encoding="utf8",newline="") as f:
            f.write(baseline[0]+"\n")
            csv.writer(f,lineterminator="\n").writerows([[f"{v:.6f}" if isinstance(v,float) else v for v in row] for row in records])
        if len(records)!=count or baseline!=(OUT/filename).read_text("utf8").splitlines():
            raise ValueError(f"Check {OUT/filename} against {DATA/filename}")
        print(filename,len(records),"OK")
