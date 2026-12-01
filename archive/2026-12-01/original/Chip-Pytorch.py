import json, torch, torch.nn as nn
import pandas as pd
import numpy as np
from torch.utils.data import Dataset, DataLoader, random_split
from sklearn.preprocessing import StandardScaler

with open("chip_config.json", encoding="utf-8") as f:
    CFG = json.load(f)
print("Chip:", CFG["chip"]["nombre"])
print("Canal:", CFG["chip"]["geometria"])

class ChipDataset(Dataset):
    def __init__(self, csv_path):
        df = pd.read_csv(csv_path)
        self.X = df[["V_plus_V","V_minus_V","Vsd_mV","T_K","D_V_nm","E_V_nm","fuga_pA","ruido_0_1"]].values.astype(np.float32)
        self.y_reg = df[["bandgap_meV","Isd_nA","T2_us","estabilidad_NV_0_1"]].values.astype(np.float32)
        self.y_clf = df[["viable_0_1","superconductor_0_1"]].values.astype(np.float32)
        self.scaler_X = StandardScaler().fit(self.X)
        self.scaler_y = StandardScaler().fit(self.y_reg)
        self.X = self.scaler_X.transform(self.X)
        self.y_reg = self.scaler_y.transform(self.y_reg)
    def __len__(self):
        return len(self.X)
    def __getitem__(self, i):
        return torch.tensor(self.X[i]), torch.tensor(self.y_reg[i]), torch.tensor(self.y_clf[i])

class ChipNet(nn.Module):
    def __init__(self):
        super().__init__()
        self.backbone = nn.Sequential(
            nn.Linear(8, 128), nn.ReLU(), nn.Dropout(0.1),
            nn.Linear(128, 128), nn.ReLU(),
            nn.Linear(128, 64), nn.ReLU(),
        )
        self.head_reg = nn.Linear(64, 4)
        self.head_clf = nn.Linear(64, 2)
    def forward(self, x):
        h = self.backbone(x)
        return self.head_reg(h), torch.sigmoid(self.head_clf(h))

def main():
    ds = ChipDataset("chip_dataset.csv")
    n_train = int(0.8 * len(ds))
    train_ds, test_ds = random_split(ds, [n_train, len(ds) - n_train])
    train_dl = DataLoader(train_ds, batch_size=64, shuffle=True)
    test_dl = DataLoader(test_ds, batch_size=64)
    model = ChipNet()
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    loss_reg = nn.MSELoss()
    loss_clf = nn.BCELoss()
    for epoch in range(60):
        model.train()
        tot = 0
        for x, y_reg, y_clf in train_dl:
            opt.zero_grad()
            pr, pc = model(x)
            loss = loss_reg(pr, y_reg) + 0.5 * loss_clf(pc, y_clf)
            loss.backward()
            opt.step()
            tot += loss.item()
        if (epoch + 1) % 10 == 0:
            print(f"Epoch {epoch+1} loss {tot/len(train_dl):.4f}")
    model.eval()
    correct = 0
    total = 0
    mae_list = []
    with torch.no_grad():
        for x, y_reg, y_clf in test_dl:
            pr, pc = model(x)
            pr_real = ds.scaler_y.inverse_transform(pr.numpy())
            y_real = ds.scaler_y.inverse_transform(y_reg.numpy())
            mae_list.append(np.mean(np.abs(pr_real - y_real)))
            pred = (pc[:, 0] > 0.5).numpy()
            correct += (pred == y_clf[:, 0].numpy()).sum()
            total += len(x)
    print(f"MAE promedio: {np.mean(mae_list):.2f}")
    print(f"Precision viable: {correct/total:.2%}")
    ejemplo = np.array([[3.0, -3.0, 10.0, 0.3, 0.6, 0.6, 0.4, 0.3]], dtype=np.float32)
    ejemplo_s = ds.scaler_X.transform(ejemplo)
    with torch.no_grad():
        pr, pc = model(torch.tensor(ejemplo_s))
        pr_real = ds.scaler_y.inverse_transform(pr.numpy())[0]
    print("Ejemplo +3V / -3V / 0V:")
    print(f"  Bandgap: {pr_real[0]:.1f} meV")
    print(f"  Isd: {pr_real[1]:.1f} nA")
    print(f"  T2: {pr_real[2]:.1f} us")
    print(f"  Estabilidad NV: {pr_real[3]:.2f}")
    print(f"  Viable: {pc[0,0].item():.2f}  Superconductor: {pc[0,1].item():.2f}")
    torch.save(model.state_dict(), "chip_model.pt")
    print("Guardado: chip_model.pt")

if __name__ == "__main__":
    main()
