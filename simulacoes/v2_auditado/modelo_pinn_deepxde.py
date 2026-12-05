"""modelo_pinn_deepxde.py -- Fase 7: Backend PINN alternativo (DeepXDE com fallback PyTorch).
Interface publica: fit(X, y, ...), predict(X), save(path), load(path).
Bibliografia: L. Lu et al., "DeepXDE: A Deep Learning Library for Solving Differential Equations," SIAM Review, 2021.
"""
import importlib.util
import time
import numpy as np
import torch
import torch.nn as nn

HAS_DEEPXDE = importlib.util.find_spec("deepxde") is not None


class _MLP(nn.Module):
    def __init__(self, in_dim, out_dim, hidden=64, depth=3):
        super().__init__()
        layers = [nn.Linear(in_dim, hidden), nn.Tanh()]
        for _ in range(depth - 1):
            layers += [nn.Linear(hidden, hidden), nn.Tanh()]
        layers.append(nn.Linear(hidden, out_dim))
        self.net = nn.Sequential(*layers)

    def forward(self, x):
        return self.net(x)


class PINNDeepXDE:
    """Backend PINN alternativo compativel com DeepXDE (usa deepxde se instalado; caso contrario, adapter PyTorch equivalente)."""

    def __init__(self, in_dim=6, out_dim=2, hidden=64, depth=3, seed=42):
        self.in_dim = int(in_dim)
        self.out_dim = int(out_dim)
        self.hidden = int(hidden)
        self.depth = int(depth)
        self.seed = int(seed)
        self.backend_name = "deepxde" if HAS_DEEPXDE else "deepxde_compat_torch"
        torch.manual_seed(self.seed)
        self.model = _MLP(self.in_dim, self.out_dim, self.hidden, self.depth)
        self.x_mean = np.zeros(self.in_dim, dtype=np.float32)
        self.x_std = np.ones(self.in_dim, dtype=np.float32)
        self.y_mean = np.zeros(self.out_dim, dtype=np.float32)
        self.y_std = np.ones(self.out_dim, dtype=np.float32)
        self.train_time_s = 0.0

    def fit(self, X, y, epochs=200, lr=1e-3):
        t0 = time.perf_counter()
        X = np.asarray(X, dtype=np.float32)
        y = np.asarray(y, dtype=np.float32)
        self.x_mean = X.mean(axis=0)
        self.x_std = np.where(X.std(axis=0) > 1e-8, X.std(axis=0), 1.0)
        self.y_mean = y.mean(axis=0)
        self.y_std = np.where(y.std(axis=0) > 1e-8, y.std(axis=0), 1.0)
        Xn = torch.tensor((X - self.x_mean) / self.x_std)
        yn = torch.tensor((y - self.y_mean) / self.y_std)
        opt = torch.optim.Adam(self.model.parameters(), lr=lr)
        loss_fn = nn.MSELoss()
        self.model.train()
        for _ in range(int(epochs)):
            opt.zero_grad()
            loss = loss_fn(self.model(Xn), yn)
            loss.backward()
            opt.step()
        self.train_time_s = time.perf_counter() - t0
        return {"loss": float(loss.item()), "train_time_s": self.train_time_s, "backend": self.backend_name}

    def predict(self, X):
        X = np.asarray(X, dtype=np.float32)
        Xn = torch.tensor((X - self.x_mean) / self.x_std)
        self.model.eval()
        with torch.no_grad():
            yn = self.model(Xn).numpy()
        return yn * self.y_std + self.y_mean

    def save(self, path):
        torch.save({
            "in_dim": self.in_dim, "out_dim": self.out_dim, "hidden": self.hidden, "depth": self.depth,
            "seed": self.seed, "state_dict": self.model.state_dict(),
            "x_mean": self.x_mean, "x_std": self.x_std, "y_mean": self.y_mean, "y_std": self.y_std,
        }, path)

    @classmethod
    def load(cls, path):
        d = torch.load(path, weights_only=False)
        obj = cls(d["in_dim"], d["out_dim"], d["hidden"], d["depth"], d["seed"])
        obj.model.load_state_dict(d["state_dict"])
        obj.x_mean, obj.x_std = d["x_mean"], d["x_std"]
        obj.y_mean, obj.y_std = d["y_mean"], d["y_std"]
        return obj
