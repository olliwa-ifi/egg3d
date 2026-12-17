
![Version](https://img.shields.io/badge/version-0.0.1-blue)
![Language](https://img.shields.io/badge/language-Python-orange)

## 🌐 Démo Interactive
Vous pouvez visualiser et manipuler l'œuf en 3D directement dans votre navigateur :
👉 [Cliquez ici pour ouvrir le visualiseur 3D](https://votre-nom-utilisateur.github.io/egg3d/glb/)


reference : https://www.mathematische-basteleien.de/eggcurves.htm

![Arthur Bouma](images/image.png)

# Oeuf 3D : surface de révolution de x² + z² = 2^z

## 1. Objet mathématique

L'objet est la surface obtenue en faisant tourner autour de l'axe Z la courbe plane d'équation **x² + z² = 2^z**. Dans le plan (r, z) avec r = |x|, la courbe se écrit **r(z) = √(2^z − z²)**. La surface est donc de révolution : une section horizontale est un cercle de rayon r(z).

Le domaine de z est l'ensemble où 2^z − z² ≥ 0. La fonction f(z) = 2^z − z² s'annule en z = 2 (2² − 2² = 0), et en un second point négatif, z ≈ −0,767, trouvé par bissection sur [−1 ; 0]. Le rayon est nul aux deux extrémités, qui forment donc deux pôles.

![Profil de la courbe x² + z² = 2^z](images/fig1_profil_rz.png)

*Figure 1 : profil r(z) symétrisé. Les pointillés marquent les bornes z_bas ≈ −0,767 et z_haut = 2. Le point rouge indique le rayon maximal.*

Le rayon maximal est atteint lorsque d/dz (2^z − z²) = 0, soit ln 2 · 2^z = 2z. La racine se situe vers z ≈ 0,485, où r_max ≈ 1,079. Le diamètre de référence est donc 2·r_max ≈ 2,16 et la hauteur de référence est Z_HIGH − Z_LOW ≈ 2,767. Ces deux valeurs donnent les proportions réelles de l'œuf et servent de valeurs par défaut.

En coordonnées polaires dans le plan XZ (x = ρcosφ, z = ρsinφ), la même courbe s'écrit **ρ² = 2^(ρ sinφ)**. En posant a = (ln 2 / 2)·sinφ, on obtient **ρ(φ) = −W(−a)/a**, où W est la fonction de Lambert (branche principale). Cette expression est réelle pour tout φ, car |a| < 1/e.

Le volume de révolution en unités naturelles vaut V = π ∫ (2^z − z²) dz sur [Z_LOW ; 2], soit environ **6,62 unités³**. Cette valeur sert de référence pour vérifier le maillage. L'aire de la région plane délimitée par la courbe polaire vaut A = ½ ∫ ρ(φ)² dφ.

**La fonction de Lambert W est l'inverse de x ↦ x·eˣ** : W(x) est le nombre qui vérifie **W(x)·e^{W(x)} = x**. Comme la fonction x·eˣ n'est pas injective, cette inversion n'est pas unique, et on parle de plusieurs branches. La branche principale W₀ est réelle pour x ≥ −1/e et renvoie des valeurs ≥ −1.
![Fonction de Lambert W et rayon polaire ρ(a)](images/fig6_fonction_lambert.png)

*Figure 6 : à gauche, les branches réelles W₀ et W₋₁ ; à droite, ρ(a) = −W₀(−a)/a. Les points rouges marquent a = ±(ln 2)/2, bornes atteintes par a lorsque φ varie.*

### Pourquoi elle apparaît ici

Partons de ρ² = 2^{ρ sinφ}. En prenant la racine carrée (ρ > 0), on obtient ρ = e^{(ln2/2)·sinφ·ρ} = e^{aρ}, avec a = (ln2/2)·sinφ. L'équation ρ = e^{aρ} n'a pas de solution élémentaire, mais elle se ramène à la forme de Lambert en posant u = −aρ :

- ρ = e^{aρ} donne −aρ·e^{−aρ}... plus simplement, en multipliant par −a : **u = −a·e^{−u}**, soit **u·e^{u} = −a**.
- Donc u = W(−a), et ρ = u/(−a) = **−W(−a)/a**.

### Pourquoi la solution est réelle

W₀ est réelle sur [−1/e, +∞[. Il faut donc |a| ≤ 1/e ≈ 0,3679. Ici |a| ≤ (ln 2)/2 ≈ 0,3466, ce qui est bien inférieur à 1/e. La marge est faible mais suffisante, et c'est pour cela que la courbe est réelle pour tout φ. Le point x = −1/e correspond à un point de branchement où deux solutions réelles fusionnent.

### Vérifications numériques

Deux cas simples permettent de contrôler la formule :

- **φ = π/2** : a = (ln 2)/2, donc ρ = e^{(ln 2)/2 · ρ}. Pour ρ = 2, on a e^{ln 2} = 2, donc ρ = 2. Le point (x, z) = (0, 2) vérifie bien 0² + 2² = 2². C'est le sommet de l'œuf.
- **φ = −π/2** : a = −(ln 2)/2, et ρ ≈ 0,767 convient. Le point (0, −0,767) correspond à la borne basse Z_LOW.

### Lien avec le code

Le calcul numérique utilise l'itération de Newton, avec pour initialisation log(1 + x) et la mise à jour w ← w − (w·eʷ − x)/(eʷ·(w + 1)). C'est pour cela que la valeur a_safe = 0,5 a été choisie : elle évite x = −1, qui n'est pas dans le domaine réel de W₀ et fait diverger le logarithme. Pour une vérification indépendante, `scipy.special.lambertw` donne la même valeur, mais scipy n'est pas une dépendance requise du projet.

## 2. Point de vue de l'utilisateur

L'utilisateur dispose de trois sliders :

- **Hauteur** (0,2 à 3,0) : hauteur totale de l'œuf, de la base (z = 0) au sommet.
- **Largeur max** (0,5 à 5,0) : diamètre maximal de l'œuf.
- **Densité** (3 à 8, en puissance de 2) : nombre d'anneaux et de segments angulaires, soit 8 à 256 par direction. Le nombre de triangles croît comme 2 × (2^k)².

Les valeurs par défaut reproduisent les proportions de la courbe mathématique. Trois vues sont affichées : la projection XZ avec les deux profils superposés, la courbe ρ(φ) en coordonnées polaires, et les deux surfaces 3D côte à côte. Un encadré compare volume, aire de surface, étanchéité du maillage et écart de Hausdorff entre les deux profils.

Deux boutons exportent au format GLB : **GLB méthode r(z)** (fichier `oeuf_rz.glb`) et **GLB méthode polaire** (fichier `oeuf_polaire.glb`). Le chemin complet du fichier s'affiche en haut de la fenêtre. En cas d'erreur, le message apparaît en rouge. Le bouton **Quit** ferme l'application.

Pour comparer les deux méthodes, il suffit de changer les sliders et de lire l'encadré : les volumes et les aires doivent être très proches, et l'écart de Hausdorff doit rester faible.

## 3. Point de vue du concepteur

### 3.1 Architecture

Le script se découpe en quatre blocs :

- **Calcul mathématique** : `_bisection` (borne Z_LOW), `lambertw0` (fonction de Lambert par la méthode de Newton, sans scipy), `polar_rho` (ρ(φ)), `polar_area_natural` (intégrale de l'aire).
- **Profils** : `profile_rz` échantillonne r(z) uniformément en z, et `profile_polar` échantillonne la courbe polaire uniformément en φ sur ]−π/2 ; π/2[, où x = ρcosφ ≥ 0.
- **Maillage** : `revolve` construit une surface de révolution fermée. Les pôles sont des sommets uniques, reliés aux premier et dernier anneaux par des éventails de triangles. Les anneaux intermédiaires sont reliés par deux triangles par quad. `make_mesh` assemble le tout et vérifie l'orientation des normales.
- **Interface** : Matplotlib et ses widgets (Slider, Button). Chaque modification recalcule les deux maillages et les graphiques. Les exports écrivent les fichiers via trimesh.

​```mermaid
flowchart LR
  A["x² + z² = 2^z"] --> B["r(z) = √(2^z − z²)"]
  A --> C["ρ(φ) = −W(−a)/a"]
  B --> D["Profil échantillonné en z"]
  C --> E["Profil échantillonné en φ"]
  D --> F["Révolution autour de Z"]
  E --> F
  F --> G["Maillage fermé"]
  G --> H["Export GLB et comparaison"]
​```

### 3.2 Choix de conception

- **Deux échantillonnages distincts** : la méthode r(z) répartit les anneaux selon z, tandis que la méthode polaire les répartit selon φ. Les deux surfaces sont mathématiquement identiques, mais leurs maillages diffèrent. C'est précisément ce qui permet la comparaison.

![Échantillonnage des deux méthodes](images/fig3_echantillonnage.png)

*Figure 3 : points d'échantillonnage. La méthode r(z) concentre les points là où la courbe varie selon z. La méthode polaire les répartit selon l'angle φ.*

- **Mise à l'échelle non uniforme** : le rayon est multiplié par sx = (largeur/2)/r_max et la hauteur par sz = hauteur/(Z_HIGH − Z_LOW). Ce choix permet d'appliquer des sliders indépendants, mais il modifie les proportions dès que l'utilisateur sort des valeurs par défaut.
- **Filtrage des anneaux dégénérés** : les points où le rayon est inférieur à 10⁻⁴ sont retirés et remplacés par les pôles. Cela évite les faces dégénérées.
- **Vérification de la fermeture** : `is_watertight` est calculé avant chaque export et affiché dans le message de statut.

### 3.3 Limites connues

- La surface est une approximation facettée : le volume du maillage est légèrement inférieur au volume analytique, et l'écart diminue avec la densité.
- La fonction de Lambert est calculée par Newton avec 50 itérations. Pour des valeurs de |a| inférieures à 1/e, la convergence est garantie, mais le code ne contrôle pas explicitement la précision.
- L'écart de Hausdorff est estimé sur 2 000 points, donc il s'agit d'une approximation numérique.
- Le rendu 3D (`plot_trisurf`) devient lent au-delà de 128 mailles par direction.

![Surface de révolution](images/fig4_surface_3d.png)

*Figure 4 : surface analytique de révolution, calculée sur une grille fine.*

![Maillage grossier](images/fig5_maillage.png)

*Figure 5 : maillage avec peu d'anneaux et de méridiens. Les segments rouges relient les pôles aux premier et dernier anneaux par des éventails de triangles.*


## 4. Comparaison des approches cartésienne et polaire

| Critère | Cartésienne r(z) | Polaire ρ(φ) |
|---|---|---|
| Formulation | r = √(2^z − z²), explicite en z | ρ = −W(−a)/a, implicite en φ via la fonction de Lambert |
| Coût de calcul | Une racine carrée par anneau | Une itération de Newton par anneau |
| Dépendance numérique | Très simple, peu de risque | Dépend de la convergence de Newton et du domaine de W |
| Paramètre d'échantillonnage | z, donc plus de points là où la courbe varie vite selon z | φ, donc répartition angulaire plus régulière autour de l'œuf |
| Gestion des pôles | Les pôles sont à z = Z_LOW et z = 2, où r = 0 | Les pôles sont à φ = ±π/2, où x = 0 |
| Lisibilité du code | Directe, adaptée à une génération de surface de révolution | Plus abstraite, mais utile pour l'aire et les courbes fermées |
| Calcul de l'aire | Intégrale de 2r(z) dz | ½ ∫ ρ(φ)² dφ, formule naturelle |
| Précision géométrique attendue | Identique en théorie, différences dues au maillage | Identique en théorie, différences dues au maillage |

Les deux approches donnent la même surface mathématique. La méthode r(z) est plus simple et plus robuste numériquement, car elle n'exige aucune fonction spéciale. La méthode polaire est plus élégante pour exprimer l'aire et pour une éventuelle extension à des courbes fermées définies par leur rayon en fonction de l'angle. Dans cette application, l'approche polaire ne fournit pas de précision supplémentaire, car les écarts observés proviennent uniquement de l'échantillonnage.

## 5. Conclusion

Le script décrit une surface de révolution dont le profil est la courbe x² + z² = 2^z. Elle se calcule de deux manières équivalentes : en cartésien par r(z) = √(2^z − z²), et en polaire par ρ(φ) = −W(−a)/a. Le programme génère les deux maillages, les compare et les exporte en GLB pour une analyse externe.

Les résultats attendus sont les suivants : les volumes, les aires et les profils des deux méthodes doivent coïncider à la précision de la discrétisation, avec un écart qui diminue lorsque la densité augmente. La méthode cartésienne reste la plus simple à maintenir. La méthode polaire constitue une vérification croisée utile et prépare des extensions comme le calcul d'aire.

![ui](images/image-1.png)Version: 
