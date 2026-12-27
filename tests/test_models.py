"""使用合成数据检查网络和指标，不读取受试者数据。"""
import os
from pathlib import Path
import sys
import unittest

os.environ["CAC_SKIP_DATA"] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/modeling"))
import numpy as np
import pandas as pd
import torch
from train import Net, neural, metrics


class ModelTests(unittest.TestCase):
    def test_outputs(self):
        torch.manual_seed(1)
        net = Net([5, 3], False)
        l, g = net([torch.randn(10, 5), torch.randn(10, 3)])
        self.assertEqual(l.shape, (10,))
        self.assertTrue(torch.isfinite(g).all())
        self.assertTrue(((g >= -4) & (g <= 4)).all())

    def test_short_training(self):
        rng = np.random.default_rng(9)
        w = [
            rng.normal(size=(24, 5)).astype("float32"),
            rng.normal(size=(24, 3)).astype("float32"),
        ]
        y = np.r_[np.zeros(8), np.linspace(0.1, 5, 8)]
        out = neural(w, y, seeds=(1,))
        self.assertEqual(set(out), {5, 10, 20, 45, 80})
        for value in out.values():
            self.assertEqual(value.shape, (24, 2))
            self.assertTrue(np.isfinite(value).all())
            self.assertTrue(((value[:, 0] >= 0) & (value[:, 0] <= 1)).all())
            self.assertTrue((value[:, 1] > 0).all())

    def test_metric_identity(self):
        f = pd.DataFrame(
            {
                "model": ["NN"] * 4,
                "z": [0, 0, 1, 3],
                "p": [0.1, 0.2, 0.8, 0.9],
                "mu": [1, 1, 1, 3],
            }
        )
        f["pred"] = f.p * f.mu
        r = metrics(f).iloc[0]
        self.assertAlmostEqual(r.MSE, float(((f.pred - f.z) ** 2).mean()))


if __name__ == "__main__":
    unittest.main()
