import numpy as np
import matplotlib.pyplot as plt

def F(x1, x2):
    return 3*x1**2 + x2**2 + 2*x1*x2 + 16*x1 + 4*x2


rs = np.array([1.0, 10.0, 100.0, 1000.0])
pts = np.array([
    [3.0, -3.0],          # старт
    [-3.599999, 2.800002], # r = 1
    [-3.937500, 3.812511], # r = 10
    [-3.993371, 3.980132], # r = 100
    [-3.999333, 3.998003], # r = 1000
])
g_vals = 4.0 - pts[1:, 1]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

# Графік 1: Лінії рівня, область Omega та траєкторія x(r)
X1, X2 = np.meshgrid(np.linspace(-6.5, 4.5, 400), np.linspace(-4.5, 6.5, 400))
Z = F(X1, X2)
cs = ax1.contour(X1, X2, Z, levels=[-20, -16, -5, 10, 30, 54, 85], colors="gray", linewidths=0.9, alpha=0.7)
ax1.clabel(cs, inline=True, fontsize=8, fmt="F=%.0f")

ax1.axhspan(4.0, 6.5, color="#2ca02c", alpha=0.18, label=r"Допустима область $\Omega: x_2 \geq 4$")
ax1.axhline(4.0, color="#2ca02c", lw=2)

ax1.plot(pts[:, 0], pts[:, 1], "o-", color="#1f77b4", lw=2.2, ms=6, label="Траєкторія $x(r)$")
ax1.scatter([-3], [1], color="crimson", s=75, zorder=6, label="Безумовний мін. $(-3; 1)$")
ax1.scatter([-4], [4], color="darkgreen", marker="*", s=140, zorder=7, label="Умовний мін. $x^* = (-4; 4)$")
ax1.scatter([3], [-3], color="black", s=70, zorder=6, label="Старт $(3; -3)$")

ax1.set_title("Метод зовнішніх штрафів (Варіант 7)")
ax1.set_xlabel("$x_1$"); ax1.set_ylabel("$x_2$")
ax1.grid(True, alpha=0.3); ax1.legend(fontsize=8.5, loc="lower left")

# Графік 2: Порушення g(x(r)) від r у логарифмічній шкалі
ax2.loglog(rs, g_vals, "o-", color="#d95f02", lw=2.2, ms=7, label="Чисельне $g(x(r))$")
ax2.loglog(rs, 2.0 / rs, "--", color="gray", lw=1.6, label=r"Асимптотика $\lambda / (2r) = 2/r$")
ax2.set_title("Спадання порушення $g(x(r))$ від $r$ (log-log)")
ax2.set_xlabel("Коефіцієнт штрафу $r$"); ax2.set_ylabel("Порушення $g(x(r))$")
ax2.grid(True, which="both", alpha=0.3); ax2.legend(fontsize=9)

plt.tight_layout()
plt.savefig("lr11_part1_var7.png", dpi=300)
plt.show()