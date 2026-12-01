import numpy as np
import matplotlib.pyplot as plt

def F(x1, x2):
    return 3*x1**2 + x2**2 + 2*x1*x2 + 16*x1 + 4*x2

def explore(y, Fy, d):
    z, Fz = y.copy(), Fy
    for i in range(2):
        t = z.copy(); t[i] += d; Ft = F(t[0], t[1])
        if Ft < Fz:
            z, Fz = t, Ft; continue
        t = z.copy(); t[i] -= d; Ft = F(t[0], t[1])
        if Ft < Fz:
            z, Fz = t, Ft
    return z, Fz

def hj_bases(x0, d0, eps=0.01):
    base = np.array(x0, float); Fb = F(base[0], base[1])
    y, Fy, d, from_pat = base.copy(), Fb, d0, False
    pts = [base.copy()]
    while True:
        z, Fz = explore(y, Fy, d)
        if Fz < Fb:
            y = z + (z - base); Fy = F(y[0], y[1])
            base, Fb, from_pat = z, Fz, True
            pts.append(base.copy())
        elif from_pat:
            y, Fy, from_pat = base.copy(), Fb, False
        else:
            d /= 2.0
            if d < eps:
                return np.array(pts)

b1  = hj_bases([3.0, -3.0], 1.0)
b07 = hj_bases([3.0, -3.0], 0.7)

X1, X2 = np.meshgrid(np.linspace(-6, 5, 400), np.linspace(-6, 4, 400))
Z = F(X1, X2)

plt.figure(figsize=(10, 7))
cs = plt.contour(X1, X2, Z, levels=[-20, -15, -5, 10, 28, 54, 85], colors="gray", linewidths=0.9, alpha=0.7)
plt.clabel(cs, inline=True, fontsize=8, fmt="F=%.0f")

plt.plot(b1[:,0],  b1[:,1],  "o--", color="#d95f02", lw=2.2, ms=6, label=f"Хук–Дживс, Δ₀ = 1.0 ({len(b1)-1} баз)")
plt.plot(b07[:,0], b07[:,1], "s-",  color="#1b9e77", lw=2.0, ms=5, label=f"Хук–Дживс, Δ₀ = 0.7 ({len(b07)-1} баз)")

plt.scatter([3], [-3], color="black", s=80, zorder=6, label="Старт $x_{(0)} = (3; -3)$")
plt.scatter([-3], [1], color="red", s=90, zorder=6, label="Мінімум $x^* = (-3; 1)$")

plt.title("Метод Хука–Дживса: лінії рівня та траєкторія базових точок (Варіант 7)", fontsize=13)
plt.xlabel("$x_1$", fontsize=12); plt.ylabel("$x_2$", fontsize=12)
plt.grid(True, alpha=0.3); plt.legend(fontsize=10); plt.tight_layout()
plt.savefig("lr10_hooke_jeeves_var7.png", dpi=300)
plt.show()