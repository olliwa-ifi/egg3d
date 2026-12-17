import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("images", exist_ok=True)

# ---------------------------------------------------------------
# Fonctions mathématiques (identiques à l'application)
# ---------------------------------------------------------------
def _bisection(f, a, b, tol=1e-12, max_iter=200):
    fa = f(a)
    for _ in range(max_iter):
        m = 0.5 * (a + b)
        fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
        if b - a < tol:
            break
    return 0.5 * (a + b)

Z_LOW = _bisection(lambda z: 2.0 ** z - z * z, -1.0, 0.0)
Z_HIGH = 2.0

def lambertw0(x, iters=50):
    x = np.asarray(x, dtype=float)
    w = np.log1p(x)
    for _ in range(iters):
        ew = np.exp(w)
        w = w - (w * ew - x) / (ew * (w + 1.0))
    return w

def polar_rho(phi):
    phi = np.asarray(phi, dtype=float)
    a = (np.log(2.0) / 2.0) * np.sin(phi)
    small = np.abs(a) < 1e-12
    a_safe = np.where(small, 1.0, a)
    rho = -lambertw0(-a_safe) / a_safe
    return np.where(small, 1.0, rho)

def r_of_z(z):
    return np.sqrt(np.clip(2.0 ** z - z * z, 0.0, None))

# Position du rayon maximal
_zz = np.linspace(Z_LOW, Z_HIGH, 20001)
_rr = r_of_z(_zz)
Z_RMAX = _zz[np.argmax(_rr)]
R_MAX = _rr.max()

# ---------------------------------------------------------------
# Figure 1 : profil r(z) et domaine de z
# ---------------------------------------------------------------
z = np.linspace(Z_LOW, Z_HIGH, 400)
r = r_of_z(z)
fig, ax = plt.subplots(figsize=(5, 6))
ax.plot(r, z, color="tab:blue", label="x = +r(z)")
ax.plot(-r, z, color="tab:blue", label="x = −r(z)")
ax.axhline(Z_LOW, ls=":", color="gray")
ax.axhline(Z_HIGH, ls=":", color="gray")
ax.plot([R_MAX], [Z_RMAX], "ro")
ax.annotate(f"r_max ≈ {R_MAX:.3f}\nz ≈ {Z_RMAX:.3f}", (R_MAX, Z_RMAX),
            xytext=(0.6, 0.2), textcoords="data", arrowprops=dict(arrowstyle="->"))
ax.text(0.05, Z_LOW, f"z_bas ≈ {Z_LOW:.3f}", va="bottom")
ax.text(0.05, Z_HIGH, "z_haut = 2", va="bottom")
ax.set_aspect("equal")
ax.set_xlabel("x")
ax.set_ylabel("z")
ax.set_title("Profil : x² + z² = 2^z")
ax.grid(alpha=0.3)
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig("images/fig1_profil_rz.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 2 : courbe polaire et superposition avec r(z)
# ---------------------------------------------------------------
phi = np.linspace(0, 2 * np.pi, 721)
rho = polar_rho(phi)
fig = plt.figure(figsize=(10, 5))
ax1 = fig.add_subplot(1, 2, 1, projection="polar")
ax1.plot(phi, rho, color="tab:green")
ax1.set_title("ρ(φ) en coordonnées polaires", pad=12)

ax2 = fig.add_subplot(1, 2, 2)
X = rho * np.cos(phi)
Zc = rho * np.sin(phi)
ax2.plot(X, Zc, "--", color="tab:green", label="Courbe polaire")
ax2.plot(np.concatenate([r, -r[::-1]]), np.concatenate([z, z[::-1]]),
         color="tab:blue", lw=1, label="Courbe r(z)")
ax2.set_aspect("equal")
ax2.set_xlabel("x")
ax2.set_ylabel("z")
ax2.set_title("Les deux courbes se superposent")
ax2.grid(alpha=0.3)
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig("images/fig2_polaire_vs_rz.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 3 : échantillonnage en z (méthode r(z)) vs en φ (méthode polaire)
# ---------------------------------------------------------------
n = 12
zs = np.linspace(Z_LOW, Z_HIGH, n + 2)[1:-1]
rs = r_of_z(zs)
phis = np.linspace(-np.pi / 2, np.pi / 2, n + 2)[1:-1]
rhos = polar_rho(phis)
xs = rhos * np.cos(phis)
zps = rhos * np.sin(phis)

fig, axes = plt.subplots(1, 2, figsize=(9, 5))
for ax, (px, pz), title in [
    (axes[0], (np.concatenate([rs, -rs]), np.concatenate([zs, zs])),
     "Méthode r(z) : pas uniforme en z"),
    (axes[1], (np.concatenate([xs, -xs]), np.concatenate([zps, zps])),
     "Méthode polaire : pas uniforme en φ"),
]:
    ax.plot(np.concatenate([r, -r[::-1]]), np.concatenate([z, z[::-1]]),
            color="lightgray", lw=1)
    ax.plot(px, pz, "o", color="tab:red", ms=4)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    ax.set_xlabel("x")
axes[0].set_ylabel("z")
fig.tight_layout()
fig.savefig("images/fig3_echantillonnage.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 4 : surface de révolution 3D
# ---------------------------------------------------------------
zg = np.linspace(Z_LOW, Z_HIGH, 80)
th = np.linspace(0, 2 * np.pi, 80)
Zg, Tg = np.meshgrid(zg, th)
Rg = r_of_z(Zg)
Xg = Rg * np.cos(Tg)
Yg = Rg * np.sin(Tg)
fig = plt.figure(figsize=(6, 6))
ax = fig.add_subplot(projection="3d")
ax.plot_surface(Xg, Yg, Zg, cmap="Blues", linewidth=0, antialiased=True)
ax.set_box_aspect((2 * R_MAX, 2 * R_MAX, Z_HIGH - Z_LOW))
ax.set_title("Surface de révolution autour de Z")
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
fig.tight_layout()
fig.savefig("images/fig4_surface_3d.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------
# Figure 5 : maillage grossier (pôles en éventail, anneaux)
# ---------------------------------------------------------------
nt = 8
zc = np.linspace(Z_LOW, Z_HIGH, 8)[1:-1]
rc = r_of_z(zc)
tt = np.linspace(0, 2 * np.pi, nt, endpoint=False)
fig = plt.figure(figsize=(6, 6))
ax = fig.add_subplot(projection="3d")
for zi, ri in zip(zc, rc):
    ax.plot(ri * np.cos(np.append(tt, tt[0])), ri * np.sin(np.append(tt, tt[0])),
            np.full(nt + 1, zi), color="tab:blue", lw=1)
for t in tt:
    ax.plot(rc * np.cos(t), rc * np.sin(t), zc, color="tab:blue", lw=0.8)
ax.plot([0, 0], [0, 0], [Z_LOW, zc[0]], color="tab:red", lw=1)
ax.plot([0, 0], [0, 0], [zc[-1], Z_HIGH], color="tab:red", lw=1)
ax.set_box_aspect((2 * R_MAX, 2 * R_MAX, Z_HIGH - Z_LOW))
ax.set_title("Maillage grossier : anneaux et pôles")
fig.tight_layout()
fig.savefig("images/fig5_maillage.png", dpi=150)
plt.close(fig)

print("Illustrations générées dans le dossier images/")
