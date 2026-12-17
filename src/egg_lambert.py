import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("images", exist_ok=True)

INV_E = 1.0 / np.e
LN2_2 = np.log(2.0) / 2.0


def lambertw0(x, iters=60):
    """Branche principale W0 (réelle pour x ≥ -1/e), méthode de Newton."""
    x = np.asarray(x, dtype=float)
    w = np.log1p(x)
    for _ in range(iters):
        ew = np.exp(w)
        w = w - (w * ew - x) / (ew * (w + 1.0))
    return w


def rho_of_a(a):
    """ρ(a) = -W0(-a)/a, avec ρ(0) = 1 par continuité."""
    a = np.asarray(a, dtype=float)
    small = np.abs(a) < 1e-12
    a_safe = np.where(small, 0.5, a)
    return np.where(small, 1.0, -lambertw0(-a_safe) / a_safe)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5))

# ---------------------------------------------------------------
# Panneau 1 : branches réelles de W
# ---------------------------------------------------------------
x0 = np.linspace(-INV_E, 4.0, 600)
ax1.plot(x0, lambertw0(x0), color="tab:blue", lw=2, label="Branche principale W₀")

# Branche W₋₁ : tracée paramétriquement, x = w·eʷ, pour w ∈ ]-∞, -1]
w_m = np.linspace(-6.0, -1.0, 800)
x_m = w_m * np.exp(w_m)
ax1.plot(x_m, w_m, color="tab:orange", lw=2, ls="--", label="Branche W₋₁")

ax1.plot([-INV_E], [-1.0], "ro", zorder=5)
ax1.annotate("point de branchement\n(-1/e, -1)", (-INV_E, -1.0),
             xytext=(0.2, -2.5), arrowprops=dict(arrowstyle="->"), fontsize=9)
ax1.plot(x0, x0, ":", color="gray", lw=1, label="y = x")
ax1.axvline(-INV_E, color="gray", lw=0.8, ls=":")
ax1.set_xlim(-0.6, 4.0)
ax1.set_ylim(-6.0, 3.0)
ax1.set_xlabel("x")
ax1.set_ylabel("W(x)")
ax1.set_title("Fonction de Lambert W (branches réelles)")
ax1.grid(alpha=0.3)
ax1.legend(fontsize=8, loc="upper left")

# ---------------------------------------------------------------
# Panneau 2 : ρ(a) = -W(-a)/a, avec les valeurs extrêmes de a
# ---------------------------------------------------------------
a = np.linspace(-INV_E, INV_E, 801)
ax2.plot(a, rho_of_a(a), color="tab:green", lw=2, label="ρ(a) = -W₀(-a)/a")
for a_val, lab in [(LN2_2, "a = +(ln 2)/2"), (-LN2_2, "a = -(ln 2)/2")]:
    rv = float(rho_of_a(a_val))
    ax2.plot([a_val], [rv], "o", color="tab:red", zorder=5)
    ax2.annotate(f"{lab}\nρ ≈ {rv:.3f}", (a_val, rv),
                 xytext=(a_val + 0.05 * np.sign(a_val), rv + 0.25),
                 fontsize=8, arrowprops=dict(arrowstyle="->"))
ax2.axvline(INV_E, color="gray", lw=0.8, ls=":")
ax2.axvline(-INV_E, color="gray", lw=0.8, ls=":")
ax2.text(INV_E, 0.05, " 1/e", color="gray", fontsize=8, va="bottom")
ax2.text(-INV_E, 0.05, "-1/e ", color="gray", fontsize=8, va="bottom", ha="right")
ax2.set_xlabel("a = (ln 2 / 2)·sin φ")
ax2.set_ylabel("ρ")
ax2.set_title("Rayon polaire ρ en fonction de a")
ax2.set_ylim(0, 2.6)
ax2.grid(alpha=0.3)
ax2.legend(fontsize=8, loc="upper right")

fig.tight_layout()
fig.savefig("images/fig6_fonction_lambert.png", dpi=150)
plt.close(fig)

print("Illustration générée : images/fig6_fonction_lambert.png")
