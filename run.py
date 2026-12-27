"""按依赖顺序运行分析。默认只核对已保存的汇总结果。"""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STAGES = {
    "download": [("py", "scripts/download.py")],
    "preprocess": [
        ("py", "scripts/preprocessing/qc.py", "MESA"),
        ("py", "scripts/preprocessing/qc.py", "PESA"),
        ("py", "scripts/preprocessing/modules.py"),
    ],
    "model": [
        ("py", "scripts/modeling/train.py"),
        ("py", "scripts/modeling/diagnose.py"),
        ("py", "scripts/modeling/validate.py"),
        ("py", "scripts/modeling/extra.py"),
        ("py", "scripts/modeling/check.py"),
        ("py", "scripts/modeling/word_v2_decomposition.py"),
        ("py", "scripts/modeling/paired4.py"),
    ],
    "molecular": [
        ("py", "scripts/molecular/extract.py"),
        ("R", "scripts/molecular/rna.R"),
        ("R", "scripts/molecular/methyl.R"),
        ("py", "scripts/molecular/replicate.py"),
        ("R", "scripts/molecular/go.R"),
        ("R", "scripts/molecular/network.R"),
        ("py", "scripts/molecular/attrib.py"),
        ("py", "scripts/molecular/atac.py"),
    ],
    "figures": [
        ("py", "scripts/modeling/figures.py"),
        ("R", "scripts/plotting/publication.R"),
    ],
    "verify": [("py", "scripts/verify.py")],
}
if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--stage", choices=[*STAGES, "all"], default="verify")
    args = p.parse_args()
    for n in [
        "data/processed/cohorts",
        "data/processed/molecular",
        "results/qc",
        "results/prediction/models",
        "results/molecular",
        "figures/prediction",
        "figures/molecular",
    ]:
        (ROOT / n).mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PYTHONUNBUFFERED"] = "1"
    for stage in list(STAGES)[:-1] if args.stage == "all" else [args.stage]:
        for lang, *cmd in STAGES[stage]:
            exe = sys.executable if lang == "py" else "Rscript"
            print("Running", stage, cmd[0], flush=True)
            subprocess.run([exe, *cmd], cwd=ROOT, env=env, check=True)
