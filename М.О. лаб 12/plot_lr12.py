import numpy as np
import matplotlib.pyplot as plt

def F(x1, x2):
    return 3*x1**2 + x2**2 + 2*x1*x2 + 16*x1 + 4*x2

X1, X2 = np.meshgrid(np.linspace(-14.5, 4.5, 400), np.linspace(-4.5, 8.5, 400))
Z = F(X1, X2)

plt.figure(figsize=(11, 7))
cs = plt.contour(X1, X2, Z, levels=[-20, -16, -13, 0, 20, 54, 130, 250], colors="gray", linewidths=0.8, alpha=0.65)
plt.clabel(cs, inline=True, fontsize=8, fmt="F=%.0f")

# Область Omega для Стіни 1 (x2 >= 4) і Стіни 2 (x1 <= -5)
plt.axhspan(4, 8.5, color="#2ca02c", alpha=0.12, label=r"$\Omega_1: x_2 \geq 4$")
plt.axhline(4, color="#2ca02c", lw=2)
plt.axvline(-5, color="#2ca02c", lw=1.6, ls="--", label=r"Стіна 2: $x_1 \leq -5$")

# Траєкторія ЛР 11 (зовнішній штраф, Стіна 1)
p_lr11 = np.array([[3, -3], [-3.6, 2.8], [-3.9375, 3.8125], [-3.9934, 3.9801], [-3.9993, 3.998]])
plt.plot(p_lr11[:, 0], p_lr11[:, 1], "o-", color="#1f77b4", lw=2, ms=5, label="ЛР 11: зовнішній штраф (Стіна 1)")

# Розен, старт (3; -3) -> проєкція (3; 4) -> (-4; 4)
plt.plot([3, 3], [-3, 4], ":", color="#d95f02", lw=2, label="Крок 0: проєкція старту (3;-3)→(3;4)")
plt.plot([3, -4], [4, 4], "s-", color="#d95f02", lw=2.6, ms=6, label="Розен, старт (3;-3): 1 крок по стіні")

# Розен, внутрішній старт (-13; 5), Стіна 1
p_in1 = np.array([[-13, 5], [-5.20875, 6.79798], [-4.56308, 4.0], [-4.0, 4.0]])
plt.plot(p_in1[:, 0], p_in1[:, 1], "^-", color="#9467bd", lw=2.2, ms=6, label="Розен, старт (-13;5): 3 кроки")

plt.scatter([-3], [1], color="crimson", s=70, zorder=6, label="Безумовний мін. (-3; 1)")
plt.scatter([-4], [4], color="darkgreen", marker="*", s=160, zorder=7, label="Умовний мін. x* = (-4; 4)")

plt.title("Метод проєкції градієнта (Розен) vs Зовнішній штраф ЛР 11 (Варіант 7)", fontsize=13)
plt.xlabel("$x_1$", fontsize=12); plt.ylabel("$x_2$", fontsize=12)
plt.grid(True, alpha=0.3); plt.legend(fontsize=8.5, loc="lower left")
plt.tight_layout()
plt.savefig("lr12_rosen_var7.png", dpi=300)
plt.show()