import os
from functools import lru_cache

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.widgets import Slider, Button
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import trimesh

# ---------------------------------------------------------------
# Bornes de z : racine de 2^z - z^2 = 0 (bissection)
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


_f = lambda z: 2.0 ** z - z * z
Z_LOW = _bisection(_f, -1.0, 0.0)   # ≈ -0.767
Z_HIGH = 2.0                        # 2^2 - 2^2 = 0

_zz = np.linspace(Z_LOW, Z_HIGH, 10001)
R_MAX_REF = np.sqrt(np.clip(2.0 ** _zz - _zz * _zz, 0.0, None)).max()

H_DEFAULT = Z_HIGH - Z_LOW          # ≈ 2.767
W_DEFAULT = 2.0 * R_MAX_REF         # ≈ 2.16


# ---------------------------------------------------------------
# Équation polaire : ρ(φ) = -W(-a)/a, a = (ln2/2)·sin φ
# ---------------------------------------------------------------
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
    # 0.5 au lieu de 1.0 : évite x = -1 (point de branchement de W)
    a_safe = np.where(small, 0.5, a)
    rho = -lambertw0(-a_safe) / a_safe
    return np.where(small, 1.0, rho)


def polar_area_natural():
    phi = np.linspace(0.0, 2.0 * np.pi, 20001)
    f = polar_rho(phi) ** 2
    return 0.5 * np.sum((f[:-1] + f[1:]) * 0.5 * np.diff(phi))


A_NATURAL = polar_area_natural()


def scales(h, w):
    sx = (w / 2.0) / R_MAX_REF          # échelle radiale
    sz = h / (Z_HIGH - Z_LOW)           # échelle verticale
    return sx, sz


# ---------------------------------------------------------------
# Profils : méthode r(z) et méthode polaire (révolution)
# ---------------------------------------------------------------
def profile_rz(k, h, w):
    """Méthode 1 : r(z) = sqrt(2^z - z²), échantillonnage uniforme en z."""
    n = 2 ** int(k)
    z = np.linspace(Z_LOW, Z_HIGH, n)
    r = np.sqrt(np.clip(2.0 ** z - z * z, 0.0, None))
    mask = r > 1e-4
    zk, rk = z[mask], r[mask]
    sx, sz = scales(h, w)
    Zs = (zk - Z_LOW) * sz
    Rs = rk * sx
    return Zs, Rs


def profile_polar(k, h, w):
    """Méthode 2 : courbe polaire, φ ∈ ]-π/2, π/2[ (x = ρcosφ ≥ 0), échantillonnage uniforme en φ."""
    n = 2 ** int(k)
    phi = np.linspace(-np.pi / 2, np.pi / 2, n + 2)[1:-1]
    rho = polar_rho(phi)
    x = rho * np.cos(phi)
    z = rho * np.sin(phi)
    mask = x > 1e-4
    sx, sz = scales(h, w)
    Rs = x[mask] * sx
    Zs = (z[mask] - Z_LOW) * sz
    return Zs, Rs


# ---------------------------------------------------------------
# Révolution autour de Z -> maillage fermé
# ---------------------------------------------------------------
def revolve(Zs, Rs, height, nt):
    """Surface de révolution fermée : pôles uniques + anneaux + éventails."""
    nr = len(Zs)
    theta = np.linspace(0.0, 2.0 * np.pi, nt, endpoint=False)

    ring_x = np.outer(Rs, np.cos(theta))
    ring_y = np.outer(Rs, np.sin(theta))
    ring_z = np.repeat(Zs[:, None], nt, axis=1)
    rings = np.stack([ring_x, ring_y, ring_z], axis=-1).reshape(-1, 3)

    verts = np.empty((nr * nt + 2, 3))
    verts[0] = [0.0, 0.0, 0.0]
    verts[1:-1] = rings
    verts[-1] = [0.0, 0.0, height]

    j = np.arange(nt)
    jn = (j + 1) % nt

    bottom = np.column_stack([np.zeros(nt, dtype=int), 1 + jn, 1 + j])

    i = np.arange(nr - 1)[:, None]
    a = 1 + i * nt + j[None, :]
    b = 1 + i * nt + jn[None, :]
    c = a + nt
    d = b + nt
    side1 = np.stack([a, d, c], axis=-1).reshape(-1, 3)
    side2 = np.stack([a, b, d], axis=-1).reshape(-1, 3)

    last = 1 + (nr - 1) * nt
    top_idx = nr * nt + 1
    top = np.column_stack([np.full(nt, top_idx), last + j, last + jn])

    faces = np.vstack([bottom, side1, side2, top])
    return verts, faces


def make_mesh(profile_fn, k, h, w):
    Zs, Rs = profile_fn(k, h, w)
    verts, faces = revolve(Zs, Rs, h, 2 ** int(k))
    mesh = trimesh.Trimesh(vertices=verts, faces=faces, process=True)
    mesh.merge_vertices()
    trimesh.repair.fix_normals(mesh)
    return mesh


# ---------------------------------------------------------------
# Comparaison des deux méthodes
# ---------------------------------------------------------------
@lru_cache(maxsize=128)
def _hausdorff_cached(h, w, n_dense=2000):
    """Écart de Hausdorff entre les deux profils denses (mis en cache par (h, w))."""
    sx, sz = scales(h, w)
    z = np.linspace(Z_LOW, Z_HIGH, n_dense)
    r = np.sqrt(np.clip(2.0 ** z - z * z, 0.0, None))
    mask = r > 1e-6
    A = np.column_stack([r[mask] * sx, (z[mask] - Z_LOW) * sz])

    phi = np.linspace(-np.pi / 2, np.pi / 2, n_dense + 2)[1:-1]
    rho = polar_rho(phi)
    x = rho * np.cos(phi)
    zp = rho * np.sin(phi)
    mask2 = x > 1e-6
    B = np.column_stack([x[mask2] * sx, (zp[mask2] - Z_LOW) * sz])

    D = np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(axis=-1))
    return float(max(D.min(axis=1).max(), D.min(axis=0).max()))


def hausdorff_profiles(h, w):
    # Arrondi pour que des valeurs de slider quasi identiques partagent le cache
    return _hausdorff_cached(round(float(h), 4), round(float(w), 4))


# ---------------------------------------------------------------
# Affichage 3D rapide avec ombrage par face
# ---------------------------------------------------------------
_LIGHT = np.array([0.3, -0.4, 0.85])
_LIGHT = _LIGHT / np.linalg.norm(_LIGHT)
_BASE = np.array(mcolors.to_rgb("skyblue"))


def draw_mesh(axis, mesh, title, h, w):
    axis.clear()
    polys = mesh.vertices[mesh.faces]                 # (nf, 3, 3)
    shade = 0.45 + 0.55 * np.abs(mesh.face_normals @ _LIGHT)
    rgb = np.clip(shade[:, None] * _BASE, 0.0, 1.0)
    rgba = np.column_stack([rgb, np.ones(len(rgb))])
    coll = Poly3DCollection(polys, facecolors=rgba, edgecolor="none", linewidths=0)
    axis.add_collection3d(coll)

    lim = w / 2.0
    axis.set_xlim(-lim, lim)
    axis.set_ylim(-lim, lim)
    axis.set_zlim(0, h)
    axis.set_box_aspect((w, w, h))
    axis.set_title(f"{title} ({len(mesh.faces)} tri.)")


# ---------------------------------------------------------------
# Interface
# ---------------------------------------------------------------
fig = plt.figure(figsize=(15, 9))

ax2d = fig.add_axes([0.03, 0.42, 0.22, 0.46])
ax_pol = fig.add_axes([0.28, 0.42, 0.20, 0.46], projection="polar")
ax3dA = fig.add_axes([0.52, 0.42, 0.22, 0.46], projection="3d")
ax3dB = fig.add_axes([0.76, 0.42, 0.22, 0.46], projection="3d")

status = fig.text(0.5, 0.955, "Prêt", ha="center", va="center",
                  fontsize=11, color="black", wrap=True)

stats_text = fig.text(0.70, 0.12, "", ha="left", va="bottom",
                      fontsize=9, family="monospace",
                      bbox=dict(boxstyle="round", fc="white", ec="0.7"))


def set_status(msg, color="black"):
    status.set_text(msg)
    status.set_color(color)
    fig.canvas.draw_idle()


ax_h = fig.add_axes([0.10, 0.25, 0.52, 0.03])
ax_w = fig.add_axes([0.10, 0.19, 0.52, 0.03])
ax_d = fig.add_axes([0.10, 0.13, 0.52, 0.03])

s_h = Slider(ax_h, "Hauteur", 0.2, 3.0, valinit=H_DEFAULT)
s_w = Slider(ax_w, "Largeur max", 0.5, 5.0, valinit=W_DEFAULT)
s_d = Slider(ax_d, "Densité (log2)", 3, 8, valinit=6, valstep=1)

ax_exA = fig.add_axes([0.10, 0.02, 0.18, 0.06])
ax_exB = fig.add_axes([0.30, 0.02, 0.18, 0.06])
ax_quit = fig.add_axes([0.50, 0.02, 0.10, 0.06])
btn_exA = Button(ax_exA, "GLB méthode r(z)")
btn_exB = Button(ax_exB, "GLB méthode polaire")
btn_quit = Button(ax_quit, "Quit")


def redraw():
    k = int(round(s_d.val))
    n = 2 ** k
    s_d.valtext.set_text(f"{n} mailles")
    h, w = s_h.val, s_w.val

    meshA = make_mesh(profile_rz, k, h, w)
    meshB = make_mesh(profile_polar, k, h, w)

    ZsA, RsA = profile_rz(k, h, w)
    ZsB, RsB = profile_polar(k, h, w)

    # --- Vue XZ : les deux profils superposés ---
    ax2d.clear()
    for Zs, Rs, style, col, lab in [
        (ZsA, RsA, "-", "tab:blue", "Méthode r(z)"),
        (ZsB, RsB, "--", "tab:green", "Méthode polaire"),
    ]:
        Rf = np.concatenate([[0.0], Rs, [0.0]])
        Zf = np.concatenate([[0.0], Zs, [h]])
        ax2d.plot(np.concatenate([Rf, -Rf[::-1]]),
                  np.concatenate([Zf, Zf[::-1]]), style, color=col, lw=1.2, label=lab)
    ax2d.legend(loc="upper right", fontsize=8)
    ax2d.set_aspect("equal", adjustable="box")
    ax2d.set_title("Projection XZ (profils)")
    ax2d.set_xlabel("x")
    ax2d.set_ylabel("z")
    ax2d.grid(True, alpha=0.3)

    # --- Vue polaire : ρ(φ) en unités naturelles ---
    phi = np.linspace(0.0, 2.0 * np.pi, 721)
    rho = polar_rho(phi)
    ax_pol.clear()
    ax_pol.plot(phi, rho, color="tab:green", lw=1.2)
    ax_pol.set_title(f"ρ(φ) — aire = {A_NATURAL:.4f}", pad=14)
    ax_pol.set_rlim(0, np.max(rho) * 1.05)

    # --- Vues 3D des deux méthodes ---
    draw_mesh(ax3dA, meshA, "Méthode r(z)", h, w)
    draw_mesh(ax3dB, meshB, "Méthode polaire", h, w)

    # --- Comparaison ---
    volA, volB = meshA.volume, meshB.volume
    areaA, areaB = meshA.area, meshB.area
    hd = hausdorff_profiles(h, w)
    rel_vol = abs(volA - volB) / abs(volA) * 100 if volA != 0 else float("nan")
    stats_text.set_text(
        f"{'':14}{'r(z)':>10}{'polaire':>10}\n"
        f"{'Volume':14}{volA:>10.4f}{volB:>10.4f}\n"
        f"{'Aire surf.':14}{areaA:>10.4f}{areaB:>10.4f}\n"
        f"{'Fermé':14}{str(meshA.is_watertight):>10}{str(meshB.is_watertight):>10}\n"
        f"Écart vol. : {rel_vol:.3f} %\n"
        f"Hausdorff profils : {hd:.2e}"
    )

    fig.canvas.draw_idle()


def export_method(profile_fn, filename, label):
    def _export(event):
        try:
            k = int(round(s_d.val))
            mesh = make_mesh(profile_fn, k, s_h.val, s_w.val)
            closed = "fermé" if mesh.is_watertight else "NON fermé"
            path = os.path.abspath(filename)
            mesh.export(path)
            set_status(f"Export {label} réussi ({len(mesh.faces)} triangles, {closed}) : {path}",
                       "black")
        except Exception as e:
            set_status(f"Erreur d'export {label} : {e}", "red")
    return _export


def quit_app(event):
    plt.close(fig)


s_h.on_changed(lambda _: redraw())
s_w.on_changed(lambda _: redraw())
s_d.on_changed(lambda _: redraw())
btn_exA.on_clicked(export_method(profile_rz, "oeuf_rz.glb", "méthode r(z)"))
btn_exB.on_clicked(export_method(profile_polar, "oeuf_polaire.glb", "méthode polaire"))
btn_quit.on_clicked(quit_app)

redraw()
plt.show()
