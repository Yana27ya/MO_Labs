import numpy as np
import matplotlib.pyplot as plt

def F(x1, x2):
    return 3*x1**2 + x2**2 + 2*x1*x2 + 16*x1 + 4*x2

fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))
X1, X2 = np.meshgrid(np.linspace(-8, 5, 400), np.linspace(-6, 7, 400))
Z = F(X1, X2)

# 1. Зовнішній штраф vs Лог-бар'єр
ax = axes[0]
ax.contour(X1, X2, Z, levels=[-20, -16, -5, 10, 30, 54], colors="gray", linewidths=0.8, alpha=0.6)
ax.axhspan(4, 7, color="#2ca02c", alpha=0.15)
ax.axhline(4, color="#2ca02c", lw=2)
p_ext = np.array([[3,-3], [-3.6,2.8], [-3.9375,3.8125], [-3.9934,3.9801], [-3.9993,3.998]])
p_bar = np.array([[0,6], [-4.5396,5.6211], [-4.0764,4.2319], [-4.0083,4.0248], [-4.0008,4.0025]])
ax.plot(p_ext[:,0], p_ext[:,1], "o-", color="#1f77b4", label="Зовнішній x(r)")
ax.plot(p_bar[:,0], p_bar[:,1], "s-", color="#9467bd", label="Бар'єр x(μ)")
ax.scatter([-4], [4], color="red", marker="*", s=130, zorder=6, label="x* = (-4; 4)")
ax.set_title("1. Зовнішній vs Лог-бар'єр"); ax.legend(fontsize=8); ax.grid(True, alpha=0.3)

# 2. Два обмеження (x2 >= 4, x1 <= -5)
ax = axes[1]
ax.contour(X1, X2, Z, levels=[-20, -13, 0, 20, 54], colors="gray", linewidths=0.8, alpha=0.6)
ax.fill_between([-8, -5], 4, 7, color="#2ca02c", alpha=0.18, label="Ω: x₂≥4, x₁≤-5")
ax.axhline(4, color="#2ca02c", lw=1.8); ax.axvline(-5, color="#2ca02c", lw=1.8)
p_2 = np.array([[3,-3], [-4,3], [-4.7606,3.8873], [-4.9708,3.9898], [-4.997,3.999]])
ax.plot(p_2[:,0], p_2[:,1], "o-", color="#d95f02", label="Траєкторія x(r)")
ax.scatter([-5], [4], color="red", marker="*", s=130, zorder=6, label="x* = (-5; 4)")
ax.set_title("2. Два обмеження"); ax.legend(fontsize=8); ax.grid(True, alpha=0.3)

# 3. Нелінійна межа (поза колом R = 5)
ax = axes[2]
ax.contour(X1, X2, Z, levels=[-20, -19, -10, 0.7, 20, 54], colors="gray", linewidths=0.8, alpha=0.6)
th = np.linspace(0, 2*np.pi, 300)
ax.fill(5*np.cos(th), 5*np.sin(th), color="crimson", alpha=0.12, label="Заборонено (r<5)")
ax.plot(5*np.cos(th), 5*np.sin(th), color="#2ca02c", lw=2)
ax.scatter([-1.55, -4.049], [-4.753, 2.930], color=["#1f77b4", "red"], s=90, zorder=6)
ax.annotate("Лок. (-1.55;-4.75)\nF=0.72", (-1.3, -4.9), fontsize=8)
ax.annotate("Глоб. (-4.05;2.93)\nF=-19.02", (-7.6, 3.6), fontsize=8)
ax.set_title("3. Поза колом x₁² + x₂² ≥ 25"); ax.set_aspect("equal"); ax.legend(fontsize=8); ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("lr11_part2_var7.png", dpi=300)
plt.show()