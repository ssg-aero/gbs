# Lecture STEP — PR 7 : seam, découpe et insertion

| | |
|---|---|
| PR | branche `feat/step-seam` |
| Document de référence | [step_reader.md](step_reader.md), § 5.4 et question 5 (décidée : découpe dans le lecteur) ; PR 4 § 3.2 ; PR 5 § 4 (proposition d'insertion de seam) |
| Fichiers | `gbs-brep/edit.h` (nouveau), `gbs-brep/brep`, `gbs-brep/pcurve.h` (projection globale), `gbs-io/step/reader.h`, `python/gbsBindBrep.cpp`, `tests/tests_brep_edit.cpp` (nouveau), `tests/tests_step_read.cpp`, `tests/in/step/` (4 fichiers, générateur), `python/tests/test_brep.py`, `News.md` |
| Statut | À valider |

## 1. Objectif de la PR

Le document prévoyait ici la **découpe des arêtes qui traversent le seam**
d'une surface périodique. Deux choix des PR précédentes ont déplacé le
problème :

- **PR 4** : une face qui ne fait pas le tour de son axe reçoit une boîte
  angulaire qui évite le seam. Ses arêtes ne traversent donc plus aucun seam.
- **PR 5** : un seam présent dans le fichier (même arête deux fois) est
  accepté.

Reste le cas, fréquent hors OCCT, d'une face qui **fait le tour sans arête de
seam** :

- une bande de cylindre bornée par deux cercles ;
- une calotte sphérique bornée par un cercle ;
- un cône borné par son seul cercle de base.

La NURBS convertie a un seam ; le fichier n'en a pas. Cette PR **insère le
seam**, et **découpe** les arêtes qu'il rencontre (proposition de la note de la
PR 5, retenue).

## 2. API

```cpp
#include <gbs-brep/edit.h>   // inclus par <gbs-brep/brep>

struct SplitEdge { EdgeId first, second; VertexId vertex; };
auto split_edge(Model<T> &m, EdgeId e, T u) -> BuildResult<SplitEdge>;
```

Python : `brep.split_edge(model, edge, u)` → `(first, second, vertex)`.

Le lecteur n'a pas d'API nouvelle : l'insertion est automatique.

## 3. Choix d'architecture et justification

### 3.1 `split_edge` : première opération d'édition du BREP

Couper une arête en u est une opération générique du palier 2 ; elle est donc
dans `gbs-brep/edit.h`, pas dans le lecteur.

- L'arête **garde son identifiant** et devient [u1, u]. Une nouvelle arête
  couvre [u, u2]. Les deux **partagent la courbe 3D** et se rejoignent en un
  nouveau sommet, à la tolérance de l'arête.
- **Tous les wires du modèle** qui utilisent l'arête sont mis à jour : une
  co-arête `Forward` devient (première, seconde), une `Reversed` (seconde,
  première). Les deux moitiés **gardent la pcurve de la co-arête** : elle est
  paramétrée comme l'arête, donc toujours exacte sur chaque moitié. Une face
  déjà construite reste valide sans recalcul (test : disque dont le cercle est
  coupé après coup, `check()` valide).
- Nom et identifiant externe sont recopiés sur la seconde moitié.
- Une arête fermée devient deux arêtes entre son sommet et le nouveau.

### 3.2 Insertion du seam dans le lecteur

Avant de construire une face, le lecteur cherche les boucles qui **s'enroulent
en u** (cumul angulaire de ±2π sur les points échantillonnés). L'insertion a
lieu si la surface est fermée en u seulement et si aucune arête n'apparaît deux
fois dans la face.

1. **Angle du seam u_s** : de préférence l'angle d'un sommet d'une boucle
   enroulée, pour éviter une découpe. Sinon, un angle régulier (64
   candidats). Dans les deux cas, u_s doit être **hors de l'étendue angulaire
   des trous** : le seam ne doit pas traverser un trou.
2. **Point de passage sur chaque boucle enroulée** : un sommet à l'angle u_s,
   sinon le point où une arête atteint u_s. Celui-ci est trouvé par bisection
   sur l'angle, et l'arête y est **coupée** (`split_edge`). Une arête
   partagée garde sa cohérence :
   - le cache des arêtes STEP associe désormais à une arête du fichier la
     **suite** de ses morceaux ;
   - une face lue plus tard reçoit les deux moitiés ;
   - une face déjà construite est mise à jour par `split_edge`.
3. **Extrémité du seam** :
   - **Bande** : le point de passage sur la seconde boucle.
   - **Calotte** : le pôle, côté de la face. Une face est à gauche de sa
     boucle vue depuis sa normale ; elle est donc côté +v si la boucle tourne
     vers +u autour de la normale de la surface (avec `same_sense`). Le pôle
     réutilise le sommet d'une `vertex_loop` s'il y en a une, sinon un sommet
     est créé.
4. **Surface et arête de seam** : la boîte de la face est [u_s, u_s + 2π] en u,
   pôle compris en v. L'arête de seam est **l'isoparamétrique exacte** u = u_s
   de la NURBS de la face (`isoU`), entre les paramètres NURBS de ses deux
   extrémités.
5. **Boucle unique** : la boucle A, le seam vers B, la boucle B, le seam
   retourné. Pour une calotte : A, le seam vers le pôle, puis retour. Les trous
   restent des trous. Le builder de la PR 5 place les deux usages du seam de
   part et d'autre et insère l'arête dégénérée au pôle.

**Si la face échoue**, l'arête de seam et le pôle créé sont effacés. Les
découpes restent : géométrie et topologie inchangées, et les autres faces qui
partagent ces arêtes les utilisent déjà.

**Non pris en charge** (la face est rapportée en échec) :

- surface fermée dans les deux directions (tore) ; levé au lot 8 de la revue
  (§ 7) quand les boucles ne s'enroulent que dans une direction ;
- plus de deux boucles enroulées ;
- boucle enroulée unique sur une surface sans pôle.

### 3.3 Correction de la projection globale (palier 1)

Un point situé à 0,09 rad **avant** le seam de la NURBS était projeté sur le
bord opposé. La recherche bornée (`extrema_surf_pnt`) s'arrête dans un minimum
local au bord u1, à 0,2 mm du point. `project_point_global` relance désormais
Gauss-Newton depuis le nœud le plus proche d'une grille 32 × 32, **seulement
si** le premier résultat n'est pas sur la surface. Le coût reste nul dans le
cas courant. Un test de non-régression le couvre.

## 4. Écarts par rapport au document de conception

| Document | Implémentation | Raison |
|---|---|---|
| PR 7 : découpe des arêtes qui traversent le seam | découpe **et insertion** du seam ; la traversée elle-même est évitée par la boîte angulaire (PR 4) | le cas réel est l'absence de seam, pas sa traversée |
| découpe propre au lecteur (question 5) | `split_edge` dans `gbs-brep/edit.h`, utilisée par le lecteur | opération générique, réutilisable au palier 2 |
| — | projection globale corrigée dans `gbs-brep/pcurve.h` | défaut révélé par une arête proche du seam |

## 5. Tests

| Test | Couvre |
|---|---|
| `tests_brep_edit.split_edge_in_free_wires` | découpe, courbe partagée, nom et identifiant recopiés, deux wires en sens opposés mis à jour, erreurs sans effet |
| `tests_brep_edit.split_edge_of_a_face_keeps_it_valid` | cercle d'un disque coupé après construction : pcurve partagée, aire inchangée, `check()` valide |
| `tests_brep_edit.projection_near_the_seam` | point à 0,09 rad avant le seam projeté exactement |
| `tests_step_read.seam_insertion` | `band_cylinder.stp` (sommets des cercles à 0 et 1 rad : un cercle coupé), `sphere_cap.stp` (calotte, pôle créé), `cone_noseam.stp` (sommet créé) : solides valides de volume exact ; `band_with_hole.stp` (trou de −0,3 à 0,3 rad) : seam placé hors du trou, les deux cercles coupés, 9 arêtes, `check()` valide |
| `test_brep.py::test_split_edge` | liaison Python |

Toutes les suites BREP et STEP passent, ainsi que les tests Python du BREP.

## 6. Points à valider

1. **`split_edge`** dans le BREP (identifiant conservé, courbe et pcurves
   partagées, tous les wires mis à jour).
2. **Insertion automatique du seam** dans le lecteur : angle d'un sommet de
   préférence, hors des trous, découpe des arêtes au besoin.
3. **Pôle d'une calotte** choisi par le sens de la boucle et `same_sense`.
4. **Découpes conservées** si la face échoue ensuite.
5. **Limites** : tore, plus de deux boucles enroulées.
6. **Correction de `project_point_global`** (grille de repli).

## 7. Revue de code (a posteriori, lot 8 de la revue du noyau BREP)

Chaque commentaire a été reproduit par une sonde ; les tests cités sont nouveaux et
échouent sur la version précédente du lecteur.

| Commentaire | Suite donnée |
|---|---|
| 1. Reporté du lot 3 ([step_pr05_ordered_wire.md](step_pr05_ordered_wire.md) § 7) : la boîte (u, v) d'une face déroulait l'angle au passage d'un pôle par le plus petit saut. Un fuseau de 4 rad entre deux méridiens devenait le fuseau complémentaire, le fuseau de π et les deux moitiés d'une sphère coupée par son seam donnaient un shell non orientable | corrigé : au passage d'un pôle, le saut d'angle suit le côté de la face (`detail::angle_step`) : une face à gauche de ses boucles en (u, v) est sous un pôle en haut de v, où le saut est dans ]−2π, 0], au-dessus d'un pôle en bas, où il est dans [0, 2π[. `parameter_box` reçoit ce sens (`same_sense`, la normale STEP étant S_u × S_v), et le lecteur l'applique aux boucles qu'il compte (`loop_turn`). Ailleurs, le plus petit saut reste la règle : la géométrie y décide seule, comme le veut le § 3.3 de [step_pr06_topology.md](step_pr06_topology.md). Testé (`faces_through_the_poles` : `half_spheres.stp`, `sphere_wedge.stp`, volumes à 1e-3 près) |
| 2. Une sphère coupée par un plan hors de son axe (x = 2,4) : la face sphérique contient les deux pôles et sa boucle ne s'enroule pas. La petite calotte était construite à sa place, et le shell n'était pas orientable | corrigé : une face dont toutes les boucles sont des trous (aire signée en (u, v) contraire à son sens) sur une surface fermée par deux pôles reçoit un seam d'un pôle à l'autre, à un angle hors des trous ; ses boucles deviennent des trous. Testé (`sphere_cut_off_axis.stp`) |
| 3. La même sphère coupée par le plan x = 0 : le cercle passe par les deux pôles, où l'angle de ses points saute de π. L'approximation des pcurves échouait | corrigé : une arête qui passe par un pôle de la surface y est coupée (`split_at_poles`), et les boucles sont rééchantillonnées. Le pôle devient un sommet de la boucle, et son passage est réglé comme au commentaire 1. Testé (`sphere_cut_through_poles.stp`) |
| 4. Limite du § 3.2 : un tore sans arête de seam échouait. C'est le cas d'un congé autour d'une arête de révolution (bande qui s'enroule en u), ou d'un coude de tuyau (boucles qui s'enroulent en v). Ces faces sont aussi courantes que les bandes de cylindre sans seam des exporteurs qui n'en écrivent pas | corrigé : le seam est inséré dans la direction où les boucles s'enroulent, u ou v (`SeamPlan::k`) : ligne iso-v, coupe des arêtes et boîte [v_s, v_s + 2π] pour un coude. Reste non pris en charge : des boucles enroulées dans les deux directions. Testé (`torus_without_seam_edge` : solides dont le volume est exact à 1e-4 près) |

## 8. Correctif : arêtes au seam dans la tolérance du fichier

Des faces sur des surfaces fermées étaient refusées quand leurs arêtes
touchaient le seam un peu à côté, dans la tolérance du fichier, et leur shell
restait ouvert. Trois causes, chacune reproduite par un cas réduit (ci-dessous) ;
`edges_on_the_seam_within_the_tolerance` et `plane_strip_narrower_than_the_tolerance`
échouent sur la version précédente.

| Cause | Correctif |
|---|---|
| A. Une arête finit **au-delà du seam** d'une surface fermée, à moins de la tolérance du fichier (quelques 1e-5 mm). Le dernier point est projeté de l'autre côté, et `make_continuous` y voit une traversée (« edge goes across the seam ») | `detail::make_continuous` reçoit `seam_tol = max(opts.tol, opts.pcurve_tol)`. S'il reste un saut, les échantillons à moins de `seam_tol` du seam en 3D (distance de S(u, v) à S sur la ligne du seam) sont repris sans résolution : ceux de l'autre côté sont ramenés **sur** le seam, du côté de leurs voisins (jamais décalés d'une période, ce qui sortirait du rectangle). L'écart de la pcurve est ensuite mesuré, aux échantillons eux-mêmes (celui ramené sur le seam est le plus loin de l'arête, de son déplacement) puis entre eux. La pcurve doit tenir `pcurve_tol`, ou l'écart des **seuls échantillons ramenés sur le seam** s'il est plus grand, et l'arête prend l'écart mesuré pour tolérance. Une vraie traversée garde son saut et reste refusée |
| A′. Une arête **le long du seam**, décalée de moins de la tolérance mais de plus que `seam_eps` (1e-7 de la période, en paramètre). Elle n'était pas reconnue comme arête du seam, ne prenait pas le côté de ses voisines, et la boucle « faisait le tour » (« wire goes around the seam ») | étape 2 de `make_face_from_wires` : un échantillon est sur le seam s'il est à `seam_eps` en paramètre **ou** à `seam_tol` en 3D. Dans `make_continuous`, une arête dont tous les échantillons sont à `seam_tol` du seam (et qui a un `hint`) est placée d'emblée du côté du `hint` |
| B. Une **bande de plan** plus étroite que la tolérance (deux droites qui se rejoignent en un sommet dans sa tolérance). Le lecteur borne le plan au dixième de l'étendue des boucles, soit moins que la tolérance : `surface_closure` voyait le plan fermé en v, puis la boucle faisait le tour du « seam » | `unbounded_box` agrandit aussi, dans une direction ouverte, une boîte qui n'est pas plus large que `tol` (même marge qu'avant : un dixième de l'étendue, et `tol` au moins). Un plan ne se ferme pas, et ses bords ne sont plus pris pour un seam |

**Surface plus étroite que la tolérance** : le critère 3D (`detail::near_seam`) ne vaut
que là où la surface est plus large que `2 seam_tol` autour de son seam (ligne iso à une
demi-période plus loin que `2 seam_tol` du seam). Sur un cylindre de rayon inférieur à la
tolérance (des congés très petits relus d'un fichier en écrivent), chaque point serait « sur
le seam » ; le seam s'y reconnaît alors au paramètre seul, comme avant.

**Surface étroite autour de son seam** : au-dessus de cette garde, mais près d'elle (un
congé d'un rayon de quelques `tol`), une vraie traversée dont le débord reste sous
`seam_tol` en 3D est reportée sur le seam, et la face perd l'angle du débord. Mesuré
sur un cylindre de rayon R, tolérance 1e-4 : à R = 2e-4, un débord de 0,5 rad est
accepté, et l'aire en (u, v) rendue est π au lieu de π + 0,5 (14 % de moins) ; à
R = 1e-3, jusqu'à 0,05 rad. L'erreur en 3D reste sous la tolérance, et `check` ne
le voit pas.

**Aucune tolérance nouvelle** : `seam_tol` est `max(opts.tol, opts.pcurve_tol)`,
la précision à laquelle `surface_closure` accepte déjà le seam. Dans le lecteur
STEP, `pcurve_tol` suit l'échelle de précision : après un échec de précision sur
une face (`EdgeOffSurface`, `PCurveApproximation`), elle est multipliée par 10, jusqu'à
`max_tolerance` (1e-2 par défaut, dans l'unité cible). `seam_tol` la suit : un débord
de 5e-3 mm peut alors être reporté sur le seam, et l'arête prend cet écart pour
tolérance. La marge de `unbounded_box` est inchangée.

**Écart mesuré aux échantillons, sur toute surface.** Une pcurve peut aussi s'écarter de
ses échantillons sans seam : `clamp_poles` ramène dans le rectangle les pôles qui en
sortent. C'est le cas d'une arête qui touche un côté du rectangle : la pcurve cubique
d'une parabole tangente à v = 0 a un pôle en v < 0. Cet écart ne relève pas la limite :
la pcurve doit tenir `pcurve_tol`, et comme il diminue avec le pas (en h² sur la
parabole), l'échantillonnage est raffiné. Il compte en revanche dans la déviation rendue.

**Effet sur les fichiers déjà lus** : les suites STEP et BREP donnent les mêmes
résultats. Ailleurs, la tolérance d'une arête peut changer : là où l'écart était le plus
grand à un échantillon, la mesure entre les échantillons le manquait, et la tolérance
augmente un peu ; des entrées « same parameter violated » de `check`, dues à cette
sous-estimation, disparaissent alors. La mesure reste un échantillonnage : l'écart
réel peut encore dépasser un peu la tolérance entre deux points de mesure.

**Tests** (`tests_brep_face_wire`) :

| Test | Couvre |
|---|---|
| `edges_on_the_seam_within_the_tolerance` | demi-cylindre [0, π], tolérance 1e-4 : arc du bas qui commence 5e-5 avant le seam (A), côté le long du seam à 1e-5 (A′), les deux ensemble. Face valide (`check`), aire π, pcurves dans [0, π]. À 1e-3 et à 0,3 rad, la traversée reste refusée (`CrossesSeam`). Avec `pcurve_tol` de 1e-3 et 1e-2 (au-dessus de `tol`, comme après l'échelle du lecteur), débords de 2e-4 à 5e-3 : face valide (`check`), tolérance de l'arête égale à la corde du débord |
| `pcurve_touching_the_border_of_an_open_surface` | arête v = c (u − 1/2)² tangente au côté v = 0 d'une surface ouverte, c de 0,05 à 2 : `clamp_poles` y déplace un pôle. Déviation sous `pcurve_tol` (1e-4), égale à l'écart mesuré à 4 097 points. Avec la limite relevée à tout écart aux échantillons, la pcurve à 9 échantillons était acceptée à 1,7e-4, 1,4e-3 et 6,9e-3 |
| `seam_of_a_cylinder_narrower_than_the_tolerance` | cylindre de rayon 1e-6, tolérance 1e-5 : face [π/2, 3π/2] construite telle quelle (sans la garde de `near_seam`, refusée : « wire goes around the seam ») |
| `plane_strip_narrower_than_the_tolerance` | bande de plan de 10 × 1,5e-4, tolérance 2,5e-4, deux droites jointes en un sommet ; plan borné comme le fait le lecteur (B). Face valide, boîte agrandie au-delà de la tolérance |

**Limites** : une arête qui finit au-delà du seam **de plus** que la tolérance
reste une traversée, à couper (`split_edge`). Une bande de plan est construite,
mais une bande aussi fine peut gêner le mailleur ailleurs dans le solide.

**Revue de c555854d** :

| Point | Suite |
|---|---|
| C1. Débord entre `tol` et `pcurve_tol` : face construite, puis refusée par `check` (« same parameter violated »). La tolérance de l'arête venait de l'écart entre les échantillons, pas de l'échantillon ramené sur le seam, le plus loin de l'arête | corrigé : l'écart est mesuré aussi aux échantillons, sur la pcurve ajustée ; l'arête prend l'écart mesuré, sans facteur forfaitaire, et le report n'est pas limité à `tol`. Testé (`edges_on_the_seam_within_the_tolerance`, `pcurve_tol` de 1e-3 et 1e-2) |
| T1. La tolérance du report suit l'échelle de précision du lecteur | dit plus haut (« Aucune tolérance nouvelle ») et dans la News |
| T2. Perte d'étendue sur une surface étroite autour de son seam | dit plus haut (« Surface étroite autour de son seam »), avec les mesures de la revue |

**Revue de 6de4255d** :

| Point | Suite |
|---|---|
| N1. La limite suivait l'écart à **tout** échantillon : sur une surface ouverte, une pcurve écartée de ses échantillons par `clamp_poles` était acceptée sans raffinement (jusqu'à 69 fois `pcurve_tol` sur le cas réduit) | corrigé : seul l'écart des échantillons ramenés sur le seam relève la limite. Testé (`pcurve_touching_the_border_of_an_open_surface`) |
| N2. « Les fichiers déjà lus donnent les mêmes résultats » : faux | remplacé par « Effet sur les fichiers déjà lus » |
